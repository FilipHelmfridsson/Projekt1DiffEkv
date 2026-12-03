function [x, u] = los_vag_Central(u0_fun, v0_fun, c, L, N, konstigtV, T)
    % Diskretisering i rum och tid
    h = L / N;
    x = linspace(0, L, N + 1)';  % Kolumnvektor med N+1 noder (j = 0..N)
    dt = konstigtV * h / c;
    M = round(T / dt);    
    dt = T / M;
    konstigtV = c * dt / h;       % Antal tidssteg

    % Nivå n = 0: Startvillkor
    ugammal = u0_fun(x);
    ugammal(1) = 0; 
    ugammal(end) = 0;

    % Nivå n = 1: Startsteg (Taylorutveckling av ordning 2)
    u = zeros(N + 1, 1);
    v0 = v0_fun(x);
    idx = 2:N; % Inre punkter
    u(idx) = ugammal(idx) + dt * v0(idx) + 0.5 * konstigtV^2 * (ugammal(idx+1) - 2*ugammal(idx) + ugammal(idx-1));

    % Tidsstegning för n = 1, ..., M-1
    uny = zeros(N + 1, 1);
    for n = 1:(M - 1)
        uny(idx) = 2*u(idx) - ugammal(idx) + konstigtV^2 * (u(idx+1) - 2*u(idx) + u(idx-1));
        
        % Skifta tidsnivåer inför nästa steg (randen förblir 0)
        ugammal = u;
        u = uny;
    end
end

u0_fun = @(x) exp(-2000*(x-0.5).^2);
v0_fun = @(x) zeros(size(x));
u_exakt_fun = @(x,t) 1/2*(u0_fun(x - c*t) + u0_fun(x + c*t));

L = 1;
c = 1;
N = 100;
T = 0.4;
konstigtV = 0.5; %v = c*deltat/h


[x100, u100] = los_vag_Central(u0_fun, v0_fun, c, L, 100, konstigtV, T);
max_err = max(abs(u100 - u_exakt_fun(x100, T)));
fprintf('Maxfel vid N = 100: %.4e\n\n', max_err); % storkelsordning e-5 verifierad

mangaN = [25, 50, 100, 200, 400];

mangaV = [0.5, 1, 1.02];

figure;

for k = 1:length(mangaV)

    konstigtV = mangaV(k);

    [x,u] = los_vag_Central(u0_fun,v0_fun,c,L,N,konstigtV,T);

    u_exakt = u_exakt_fun(x,T);

    subplot(3,1,k);
    plot(x,u,'b',x,u_exakt,'r--');
    legend('Numerisk','Exakt');
    title(['couranttal = ',num2str(konstigtV)]);
    xlabel('x');
    ylabel('u(x,T)');
    grid on;

end


% b)
function [x, u] = los_vag_uppvind(u0_fun, c, L, N, konstigtV, T)
    % Diskretisering i rum och tid
    h = L / N;
    x = linspace(0, L, N + 1)';
    
    dt_ungefar = konstigtV * h / c;
    M = round(T / dt_ungefar);
    dt = T / M;
    konstigtV = c * dt / h;

    % Startvillkor vid t = 0: dela upp pulsen i två halvor
    uR = 0.5 * u0_fun(x);
    uL = 0.5 * u0_fun(x);
    uR(1) = 0; uR(end) = 0;
    uL(1) = 0; uL(end) = 0;

    uR_ny = zeros(N + 1, 1);
    uL_ny = zeros(N + 1, 1);

    % Tidsstegning för n = 0, ..., M-1
    for n = 1:M
        % uR rör sig åt höger: uppdatera index 2 till N+1 med bakåtdifferens
        uR_ny(2:N+1) = uR(2:N+1) - konstigtV * (uR(2:N+1) - uR(1:N));
        
        % uL rör sig åt vänster: uppdatera index 1 till N med framåtdifferens
        uL_ny(1:N) = uL(1:N) - konstigtV * (uL(1:N) - uL(2:N+1));

        % Randvillkor u = uR + uL = 0 vid x=0 (index 1) och x=L (index N+1)
        uR_ny(1) = -uL_ny(1);
        uL_ny(N+1) = -uR_ny(N+1);

        % Uppdatera inför nästa steg
        uR = uR_ny;
        uL = uL_ny;
    end

    % Totala vågen är summan av höger- och vänstervågen
    u = uR + uL;
end

% c)

L = 1;
c = 1;
konstigtV = 0.5;
T = 0.3;
u0_fun = @(x) exp(-300*(x-0.5).^2);
v0_fun = @(x) zeros(size(x));

u_exakt_fun = @(x,t) 1/2*(u0_fun(x - c*t) + u0_fun(x + c*t));

i = 1;

steglangder = 5;
for N = [100.*(2.^[0:steglangder])]
    h = L / N;
    [x, u_num] = los_vag_uppvind(u0_fun,c,L,N,konstigtV,T);
    [x2, u_num2] = los_vag_Central(u0_fun, v0_fun, c, L, N, konstigtV, T);
    
    u_ex(i) = u_exakt_fun(x, T);
    
    % Diskret 2-norm
    fel_2norm_upvind(i) = sqrt(h * sum((u_num - u_ex).^2));
    fel_2norm_central(i) = sqrt(h * sum((u_num2 - u_ex).^2));

    i = i+1;
end

% Noggrannhetsordning p = log2(fel_förra / fel_nu)
ordning = [NaN, log2(fel_2norm_upvind(1:end-1) ./ fel_2norm(2:end))];
ordning2 = [NaN, log2(fel_2norm_central(1:end-1) ./ fel_2norm(2:end))];

% Utskrift av tabell
fprintf('%6s  %12s  %8s\n', 'N', 'fel 2-norm', '0rdning');
fprintf('---------------------------------\n');

i = 1;

for N = [100.*(2.^[0:steglangder])]
    fprintf('%6d  %12.4e  %8.3f\n', N, fel_2norm(i), ordning(i));
    i = i+1;
end
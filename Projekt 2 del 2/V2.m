function [x, u] = solve_wave_central(u0_fun, v0_fun, c, L, N, konstigtV, T)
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


[x100, u100] = solve_wave_central(u0_fun, v0_fun, c, L, 100, konstigtV, T);
max_err = max(abs(u100 - u_exakt_fun(x100, T)));
fprintf('Maxfel vid N = 100: %.4e\n\n', max_err); % storkelsordning e-5 verifierad

mangaN = [25, 50, 100, 200, 400];

mangaV = [0.5, 1, 1.02];

figure;

for k = 1:length(mangaV)

    konstigtV = mangaV(k);

    [x,u] = solve_wave_central(u0_fun,v0_fun,c,L,N,konstigtV,T);

    u_exakt = u_exakt_fun(x,T);

    subplot(3,1,k);
    plot(x,u,'b',x,u_exakt,'r--');
    legend('Numerisk','Exakt');
    title(['couranttal = ',num2str(konstigtV)]);
    xlabel('x');
    ylabel('u(x,T)');
    grid on;

end

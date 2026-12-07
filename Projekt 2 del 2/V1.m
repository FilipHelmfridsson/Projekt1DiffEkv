function [x, u] = los_vag_central(u0_fun, v0_fun, c, L, N, konstigtV, T)
    %Diskretisering i rum och tid
    h = L / N;
    x = linspace(0, L, N + 1)';%Kolumnvektor med N+1 noder (j = 0..N)
    dt = konstigtV * h / c;
    M = round(T / dt); %Antal tidssteg

    %Startvillkor
    ugammal = u0_fun(x);
    ugammal(1) = 0; 
    ugammal(end) = 0;

    %Nivå n = 1: Startsteg (Taylorutveckling
    u = zeros(N + 1, 1);
    v0 = v0_fun(x);
    idx = 2:N;%Inre punkter
    u(idx) = ugammal(idx) + dt * v0(idx) + 0.5 * konstigtV^2 * (ugammal(idx+1) - 2*ugammal(idx) + ugammal(idx-1));

    %Tidsstegning för n = 1, ..., M-1
    uny = zeros(N + 1, 1);
    for n = 1:(M - 1)
        %schemat
        uny(idx) = 2*u(idx) - ugammal(idx) + konstigtV^2 * (u(idx+1) - 2*u(idx) + u(idx-1));
        ugammal = u;
        u = uny;
    end
end

%exakt analytisk lösnign
u0_fun = @(x) sin(pi*x);
v0_fun = @(x) zeros(size(x));
u_exakt_fun = @(x, t) sin(pi*x)*cos(pi*t);

L = 1;
c = 1;
konstigtV = 0.5;%v = c*deltat/h Courantal
T = 0.7;

[x100, u100] = los_vag_central(u0_fun, v0_fun, c, L, 100, konstigtV, T);
max_err = max(abs(u100 - u_exakt_fun(x100, T)));

mangaN = [25, 50, 100, 200, 400];

for k = 1:length(mangaN)
    N = mangaN(k);
    h = L / N;

    [x, u_num] = los_vag_central(u0_fun, v0_fun, c, L, N, konstigtV, T);
    u_ex = u_exakt_fun(x, T);
    
    %Diskret 2-norm
    fel_2norm(k) = sqrt(h * sum((u_num - u_ex).^2));
end

mangaN
fel_2norm
%Noggrannhetsordning
ordning = [NaN, log2(fel_2norm(1:end-1) ./ fel_2norm(2:end))]

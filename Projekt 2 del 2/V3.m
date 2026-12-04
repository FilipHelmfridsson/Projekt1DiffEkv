function [x, Um] = poisson2d(N, f)
    % -Laplace u = f på (0,1)^2, u = 0 på randen

    h = 1/N;
    x = (0:N) * h;
    xi = x(2:N);                                     % inre punkter

    n = N - 1;
    
    e = ones(n, 1);

    T = spdiags([-e 2*e -e], -1:1, n, n) / h^2;      % -u_xx i 1D

    I = speye(n);

    A = kron(I, T) + kron(T, I);                     % fempunktsstencilen

    [X, Y] = ndgrid(xi, xi);                         % X(i,j) = x_i, Y(i,j) = y_j

    F = f(X, Y);                                     % F(i,j) = f(x_i, y_j)

    U = A \ F(:);                                    % F(:) staplar kolumner

    Um = zeros(N + 1);                               % Um: lösningen på nätet

    Um(2:N, 2:N) = reshape(U, n, n);                 % Um(i+1,j+1) = u_{i,j}
end


function [x, Um] = poisson2d_var(N, f, a)
    % -div(a grad u) = f på (0,1)^2, u = 0 på randen, stencil (4)
    % a tas i halvpunkterna -> symmetrisk matris

    h = 1/N;
    x = (0:N) * h;
    n = N - 1;

    % Förallokera: högst 5 element per rad (diagonal + 4 grannar)
    I = zeros(5*n^2, 1); J = I; V = I;
    F = zeros(n^2, 1);
    p = 0;                                           % antal ifyllda element

    for j = 1:n
        for i = 1:n
            k  = i + n*(j-1);                        % radnummer för nod (i,j)
            xi = x(i+1); yj = x(j+1);                % x(1) = 0, alltså x_i = x(i+1)

            aE = a(xi + h/2, yj);
            aW = a(xi - h/2, yj);
            aN = a(xi, yj + h/2);
            aS = a(xi, yj - h/2);

            % Diagonalelement
            p = p + 1; I(p) = k; J(p) = k; V(p) = (aE + aW + aN + aS)/h^2;

            % Grannar, bara om de ligger i det inre (U = 0 på randen)
            if i < n, p = p + 1; I(p) = k; J(p) = k + 1; V(p) = -aE/h^2; end
            if i > 1, p = p + 1; I(p) = k; J(p) = k - 1; V(p) = -aW/h^2; end
            if j < n, p = p + 1; I(p) = k; J(p) = k + n; V(p) = -aN/h^2; end
            if j > 1, p = p + 1; I(p) = k; J(p) = k - n; V(p) = -aS/h^2; end

            F(k) = f(xi, yj);
        end
    end

    A = sparse(I(1:p), J(1:p), V(1:p), n^2, n^2);

    U = A \ F;

    Um = zeros(N + 1);
    Um(2:N, 2:N) = reshape(U, n, n);                 % Um(i+1,j+1) = u_{i,j}
end



% V3 a) Poissons ekvation -Laplace u = f på (0,1)^2, u = 0 på randen
%
% Test: f = 2*pi^2*sin(pi*x)*sin(pi*y) har den exakta lösningen
%       u = sin(pi*x)*sin(pi*y)

% Anrop och plot
f = @(x, y) 2*pi^2*sin(pi*x).*sin(pi*y);
[x, Um] = poisson2d(100, f); % lösning på nätet
figure;
contourf(x, x, Um'); colorbar
xlabel('x'); ylabel('y'); axis equal
title('Numerisk lösning, N = 100');

% Verifiering: maxfel och noggrannhetsordning när h halveras
mangaN = [10, 20, 40, 80, 160];
u = @(x, y) sin(pi*x).*sin(pi*y);       % exakt lösning (.* elementvis)
fel_max = zeros(size(mangaN));

for k = 1:length(mangaN)
    [x, Um] = poisson2d(mangaN(k), f);   % lösning på nätet
    [X, Y] = ndgrid(x, x);               % samma ordning som Um(i,j) = u(x_i, y_j)
    fel_max(k) = max(abs(Um - u(X, Y)), [], 'all');
end

% Noggrannhetsordning p = log2(fel_förra / fel_nu)
ordning = [NaN, log2(fel_max(1:end-1) ./ fel_max(2:end))];

fprintf('%6s  %12s  %8s\n', 'N', 'maxfel', 'ordning');
fprintf('------------------------------\n');
for k = 1:length(mangaN)
    fprintf('%6d  %12.4e  %8.3f\n', mangaN(k), fel_max(k), ordning(k));
end
% Ordningen går mot 2, som väntat för fempunktsstencilen (fel = O(h^2)).

% b) 

%% V3 b) Variabel koefficient

% Kontroll 1: a = 1 i nya lösaren ska ge samma som a)
N = 40;
[~, U_kron] = poisson2d(N, f);
[~, U_var1] = poisson2d_var(N, f, @(x, y) 1);
fprintf('\nKontroll a = 1:  max|U_var - U_kron| = %.2e\n', max(abs(U_var1 - U_kron), [], 'all'));

% Kontroll 2: a = 2 ska ge halva lösningen för a = 1
[~, U_var2] = poisson2d_var(N, f, @(x, y) 2);
fprintf('Kontroll a = 2:  max|U(a=2) - U(a=1)/2| = %.2e\n', max(abs(U_var2 - U_var1/2), [], 'all'));

% Värmekälla f = 1, jämför a = 1 med dåligt ledande område i mitten
N = 80;
f1 = @(x, y) 1;
a_mitt = @(x, y) 1 - 0.95*exp(-30*((x - 1/2).^2 + (y - 1/2).^2));

[x, U_a1]   = poisson2d_var(N, f1, @(x, y) 1);
[x, U_amid] = poisson2d_var(N, f1, a_mitt);

umax = max([U_a1(:); U_amid(:)]);                % gemensam färgskala

figure;
subplot(1,2,1);
contourf(x, x, U_a1', 20); clim([0 umax]); colorbar
xlabel('x'); ylabel('y'); axis equal tight
title('a = 1');

subplot(1,2,2);
contourf(x, x, U_amid', 20); clim([0 umax]); colorbar
xlabel('x'); ylabel('y'); axis equal tight
title('a = 1 - 0.95 e^{-30 r^2}');

fprintf('Max temperatur a = 1:         %.4f\n', max(U_a1(:)));
fprintf('Max temperatur variabel a:    %.4f\n', max(U_amid(:)));

% Förklaring:
% Temperaturen är högst i mitten i båda fallen, eftersom värmen som bildas
% där har längst väg ut till kanterna där u = 0. Med variabel a är mitten
% dåligt ledande (a = 0.05), så värmen som bildas där har svårt att ta sig
% ut och temperaturen blir högre (max ca 0.099 mot 0.074, ca 35 %). Flödet a*grad(u) måste vara
% ungefär kontinuerligt, så där a är litet blir grad(u) stort -> en brant
% topp i mitten. Utanför det dåligt ledande området liknar lösningen fallet a = 1.

% c)

mangaN = [20, 40, 80, 160, 320];
uhalv = zeros(size(mangaN));

for k = 1:length(mangaN)
    N = mangaN(k);
    [~, U] = poisson2d_var(N, f1, a_mitt);   % samma problem som i b)
    uhalv(k) = U(N/2 + 1, N/2 + 1);           % x = 1/2 ligger på index N/2+1 (x(1) = 0)
end

d = diff(uhalv);                    % skillnader mellan på varandra följande värden
kvot = d(1:end-1) ./ d(2:end);      % ordning 2 -> kvoten går mot 4

format shortG
disp('u(1/2,1/2):'); disp(uhalv)
disp('Skillnader:'); disp(d)
disp('Kvoter:');     disp(kvot)

% Ordning 2: u_N = u + C*h^2  =>  u_N - u_2N = (3/4)*C*h^2, så skillnaderna
% minskar med faktor 4 när h halveras. Felet i u_N är C*h^2:
fel20  = 4/3 * abs(d(1));      % ur N = 20 och 40
fel320 = 1/3 * abs(d(end));    % C*h_320^2 = (1/4)*C*h_160^2 = d/3
fprintf('Uppskattat fel N = 20:  %.2e\n', fel20);
fprintf('Uppskattat fel N = 320: %.2e\n', fel320);
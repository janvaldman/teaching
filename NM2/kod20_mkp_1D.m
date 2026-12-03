% Metoda konecnych prvku (MKP) v 1D: -u'' = f na (0,1), u(0) = u(1) = 0
% Po castech linearni (hatove) bazove funkce na rovnomerne siti.
neumann = true;                         % prepinac: true = navic priklad s Neumannovou podminkou
f = @(x) pi^2*sin(pi*x);                % prava strana
uExact = @(x) sin(pi*x);                % presne reseni
NeAll = [5 10 20 40 80];                % pocty prvku (intervalu)

eMax = zeros(size(NeAll));
for j = 1:numel(NeAll)
    Ne = NeAll(j); h = 1/Ne; x = h*(0:Ne);   % uzly x_0, ..., x_Ne
    N = Ne + 1;                              % pocet uzlu

    % Sestaveni globalnich matic z lokalnich (prvkovych) matic
    Kloc = [1 -1; -1 1]/h;                   % lokalni matice tuhosti
    Mloc = [2 1; 1 2]*h/6;                   % lokalni matice hmotnosti
    K = zeros(N); M = zeros(N);
    for k = 1:Ne
        idx = [k k+1];                       % globalni cisla uzlu prvku k
        K(idx,idx) = K(idx,idx) + Kloc;
        M(idx,idx) = M(idx,idx) + Mloc;
    end
    F = M*f(x)';                             % prava strana: f nahradime interpolanti

    % Homogenni Dirichletovy podminky: vynechame prvni a posledni uzel
    in = 2:N-1;
    u = zeros(N,1);
    u(in) = K(in,in) \ F(in);

    eMax(j) = max(abs(u - uExact(x)'));      % chyba v uzlech

    if j == 2                                % graf pro Ne = 10
        figure(1)
        xx = linspace(0,1,400);
        hp = plot(xx, uExact(xx), 'k-', x, u, 'o-');
        set(hp, 'LineWidth', 2); grid on; xlabel('x'); ylabel('u')
        legend('presne reseni', 'MKP', 'Location', 'south')
        title(sprintf('MKP pro %d prvku', Ne))
    end
end

% Vypis chyb a radu konvergence (krok se zmensuje 2x)
p = log2(eMax(1:end-1)./eMax(2:end));
fprintf('\n  %5s %8s |  %10s  %5s\n', 'Ne', 'h', 'max chyba', 'p');
fprintf('%s\n', repmat('-', 1, 36));
for j = 1:numel(NeAll)
    if j == 1, pStr = '-'; else, pStr = sprintf('%.2f', p(j-1)); end
    fprintf('  %5d %8.4f |  %10.2e  %5s\n', NeAll(j), 1/NeAll(j), eMax(j), pStr);
end

% Vlastni cisla: -u'' = lambda*u  ->  K*u = lambda*M*u (Ne = 10)
Ne = 10; h = 1/Ne; N = Ne + 1;
K = zeros(N); M = zeros(N);
for k = 1:Ne
    idx = [k k+1];
    K(idx,idx) = K(idx,idx) + [1 -1; -1 1]/h;
    M(idx,idx) = M(idx,idx) + [2 1; 1 2]*h/6;
end
in = 2:N-1;
lam = sort(eig(K(in,in), M(in,in)));
fprintf('\n  Vlastni cisla (Ne = %d):\n', Ne);
fprintf('  %3s %12s %12s %10s\n', 'k', 'MKP', '(k*pi)^2', 'rel. chyba');
for k = 1:4
    lex = (k*pi)^2;
    fprintf('  %3d %12.4f %12.4f %10.2e\n', k, lam(k), lex, (lam(k)-lex)/lex);
end
fprintf('\n');

% Neumannova podminka: -u'' = 1, u(0) = 0, u'(1) = g, presne reseni u = (1+g)*x - x^2/2
if neumann
    g = 1; Ne = 4; h = 1/Ne; x = h*(0:Ne); N = Ne + 1;
    K = zeros(N); M = zeros(N);
    for k = 1:Ne
        idx = [k k+1];
        K(idx,idx) = K(idx,idx) + [1 -1; -1 1]/h;
        M(idx,idx) = M(idx,idx) + [2 1; 1 2]*h/6;
    end
    F = M*ones(N,1);                    % f = 1
    F(N) = F(N) + g;                    % Neumannova podminka: clen g*v(1) v prave strane
    in = 2:N;                           % vynechame jen levy uzel (Dirichlet), pravy ponechame
    u = zeros(N,1);
    u(in) = K(in,in) \ F(in);
    uN = (1+g)*x' - x'.^2/2;
    fprintf('  Neumannova podminka (g = %g, Ne = %d):\n', g, Ne);
    fprintf('  %6s %10s %10s\n', 'x', 'MKP', 'presne');
    fprintf('  %6.3f %10.5f %10.5f\n', [x; u'; uN']);
    fprintf('\n');

    figure(2)
    xx = linspace(0,1,200);
    hp = plot(xx, (1+g)*xx - xx.^2/2, 'k-', x, u, 'o-');
    set(hp, 'LineWidth', 2); grid on; xlabel('x'); ylabel('u')
    legend('presne reseni', 'MKP', 'Location', 'southeast')
    title(sprintf('u(0) = 0, u''(1) = %g', g))
end

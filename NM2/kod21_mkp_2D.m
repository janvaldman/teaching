% Metoda konecnych prvku ve 2D: -Laplace(u) = f na (0,1)^2, u = 0 na hranici
% Linearni prvky na trojuhelnicich (pravidelna sit: kazdy ctverec deleny na 2 trojuhelniky).
f = @(x,y) 2*pi^2*sin(pi*x).*sin(pi*y);  % prava strana
uExact = @(x,y) sin(pi*x).*sin(pi*y);     % presne reseni
nAll = [4 8 16 32 64 128 256];                       % pocty dilku v kazdem smeru
jPlot = [2 3 4];                          % indexy v nAll, pro ktere se vykresli sit a reseni (kazde do vlastniho okna)
saveFigs = true;                        % true = obrazky reseni ulozit jako mkp2D_reseni_n<n>.png (pro prednasku)

eMax = zeros(size(nAll));
for j = 1:numel(nAll)
    n = nAll(j); h = 1/n;
    [X, Y] = meshgrid(0:h:1); P = [X(:) Y(:)];    % uzly (N x 2)
    N = size(P,1); id = @(i,k) (k-1)*(n+1) + i;   % cislo uzlu (i-ty v ose y, k-ty v ose x)
    T = zeros(2*n^2, 3); t = 0;                   % trojuhelniky (cisla vrcholu)
    for k = 1:n
        for i = 1:n
            a = id(i,k); b = id(i,k+1); c = id(i+1,k+1); d = id(i+1,k);
            t = t + 1; T(t,:) = [a b c];
            t = t + 1; T(t,:) = [a c d];
        end
    end

    % Sestaveni globalnich matic z lokalnich matic 3x3:
    % prispevky ukladame do seznamu (radek, sloupec, hodnota) a matici vytvorime najednou,
    % opakovane pricitani do ridke matice K(idx,idx) = ... je velmi pomale
    nT = size(T,1);
    I = zeros(9*nT,1); J = I; VK = I; VM = I;
    Mloc = [2 1 1; 1 2 1; 1 1 2]/12;
    for t = 1:nT
        idx = T(t,:);
        B = [ones(3,1) P(idx,:)];                 % 3x3: [1 x y] ve vrcholech
        area = abs(det(B))/2;                     % obsah trojuhelniku
        C = B \ eye(3);                           % sloupce: koeficienty bazovych funkci a + b*x + c*y
        G = C(2:3,:)';                            % radky: gradienty bazovych funkci
        r = 9*(t-1) + (1:9);                      % pozice v seznamu
        [jj, ii] = meshgrid(idx, idx);
        I(r) = ii(:); J(r) = jj(:);
        VK(r) = reshape(area*(G*G'), 9, 1);       % lokalni matice tuhosti
        VM(r) = reshape(area*Mloc, 9, 1);         % lokalni matice hmotnosti
    end
    K = sparse(I, J, VK, N, N);                   % stejne indexy se automaticky secetou
    M = sparse(I, J, VM, N, N);
    F = M*f(P(:,1),P(:,2));

    % Dirichletova podminka u = 0: vynechame uzly na hranici
    bnd = P(:,1)==0 | P(:,1)==1 | P(:,2)==0 | P(:,2)==1;
    in = find(~bnd);
    u = zeros(N,1);
    u(in) = K(in,in) \ F(in);

    eMax(j) = max(abs(u - uExact(P(:,1),P(:,2))));

    if ismember(j, jPlot)                         % sit a reseni pro zvolene indexy
        figure(find(jPlot == j))
        set(gcf, 'Position', [100 100 1000 420]); % siroke okno pro 2 grafy vedle sebe
        subplot(1,2,1)                            % sit (triangulace)
        triplot(T, P(:,1), P(:,2), 'k'); hold on
        plot(P(in,1), P(in,2), 'b.', 'MarkerSize', 10); hold off   % vnitrni uzly
        axis equal tight; xlabel('x'); ylabel('y')
        title(sprintf('sit: n = %d, %d trojuhelniku', n, size(T,1)))
        subplot(1,2,2)                            % reseni
        trisurf(T, P(:,1), P(:,2), u); colorbar
        xlabel('x'); ylabel('y'); zlabel('u')
        title('reseni MKP')
        if saveFigs                               % pro prednasku ulozime jen reseni
            fs = figure('Visible', 'off', 'Position', [100 100 560 450]);
            trisurf(T, P(:,1), P(:,2), u); colorbar
            xlabel('x'); ylabel('y'); zlabel('u')
            caxis([0 1]); zlim([0 1])            % stejna barevna skala a osa z pro vsechny site
            set(findall(fs, '-property', 'FontSize'), 'FontSize', 18)
            exportgraphics(fs, sprintf('mkp2D_reseni_n%d.png', n), 'Resolution', 300);
            close(fs)
        end
    end
end

p = log2(eMax(1:end-1)./eMax(2:end));
fprintf('\n  %4s %8s %8s |  %10s  %5s\n', 'n', 'h', 'pocet T', 'max chyba', 'p');
fprintf('%s\n', repmat('-', 1, 46));
for j = 1:numel(nAll)
    if j == 1, pStr = '-'; else, pStr = sprintf('%.2f', p(j-1)); end
    fprintf('  %4d %8.4f %8d |  %10.2e  %5s\n', nAll(j), 1/nAll(j), 2*nAll(j)^2, eMax(j), pStr);
end
fprintf('\n');

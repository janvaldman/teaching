% Explicitni Euler, implicitni Euler (a volitelne implicitni lichobeznikova metoda)
% pro ulohu y*y' = 2*x^4, y(0) = 1 na [0,2]
lichobeznik = false;                    % prepinac: true = pocitat i implicitni lichobeznikovou metodu

f = @(x,y) 2*x.^4./y;                   % prava strana y' = f(x,y)
dfdy = @(x,y) -2*x.^4./y.^2;            % derivace f podle y (pro Newtona)
yExact = @(x) sqrt(4*x.^5/5 + 1);       % presne reseni
x0 = 0; y0 = 1; xMax = 2;               % pocatecni podminka a konec intervalu
nAll = [10 100 1000 10000];             % pocty kroku

e = zeros(numel(nAll),3);               % chyby v bode xMax: expl. Euler, impl. Euler, lichobeznik
dQ = zeros(numel(nAll),1);              % rozdil Newton vs. primy vzorec (impl. Euler)
for j = 1:numel(nAll)
    n = nAll(j); h = (xMax - x0)/n; x = x0 + h*(0:n);
    yE = y0*ones(1,n+1); yI = yE; yT = yE; yQ = yE;   % aproximace v uzlech x
    for i = 1:n
        yE(i+1) = yE(i) + h*f(x(i),yE(i));               % explicitni Euler

        z = yI(i);                                       % implicitni Euler:
        for k = 1:20                                     % Newton pro
            g  = z - yI(i) - h*f(x(i+1),z);              % g(z) = z - y_i - h*f(x_{i+1},z) = 0
            dg = 1 - h*dfdy(x(i+1),z);
            z  = z - g/dg;
        end
        yI(i+1) = z;

        % kontrola: implicitni Euler primo jako kladny koren kvadraticke rovnice
        % y_{i+1}^2 - y_i*y_{i+1} - 2*h*x_{i+1}^4 = 0
        yQ(i+1) = (yQ(i) + sqrt(yQ(i)^2 + 8*h*x(i+1)^4))/2;

        if lichobeznik
            z = yT(i);                                   % implicitni lichobeznikova metoda:
            for k = 1:20                                 % Newton pro
                g  = z - yT(i) - h/2*(f(x(i),yT(i)) + f(x(i+1),z));   % g(z) = 0
                dg = 1 - h/2*dfdy(x(i+1),z);
                z  = z - g/dg;
            end
            yT(i+1) = z;
        end
    end
    e(j,:) = abs([yE(end) yI(end) yT(end)] - yExact(xMax));
    dQ(j) = max(abs(yI - yQ));

    if j == 1                           % graf reseni pro nejmensi n
        figure(1)
        xx = linspace(x0, xMax);
        hp = plot(xx, yExact(xx), 'k-', x, yE, 'o-', x, yI, 's-'); hold on
        if lichobeznik
            hp = [hp; plot(x, yT, '^-')];
            legend('presne reseni', 'explicitni Euler', 'implicitni Euler', 'lichobeznik', ...
                   'Location', 'northwest')
        else
            legend('presne reseni', 'explicitni Euler', 'implicitni Euler', 'Location', 'northwest')
        end
        set(hp, 'LineWidth', 2)             % tlustsi cary
        hold off; grid on; xlabel('x'); ylabel('y')
        title(sprintf('Aproximace reseni pro n = %d', n))
    end
end

% Rad konvergence: krok se zmensuje 10x, proto p = log10(e_h/e_{h/10})
p = log10(e(1:end-1,:)./e(2:end,:));

% Vypis tabulky (sloupec lichobezniku jen pri zapnutem prepinaci)
names = {'expl. Eul.', 'impl. Eul.', 'lichobez.'};
nM = 2 + lichobeznik;                   % pocet vypisovanych metod
hAll = (xMax - x0)./nAll;
fprintf('\n  %7s', 'h');
for m = 1:nM, fprintf(' |  %9s  %5s', names{m}, 'p'); end
fprintf('\n%s\n', repmat('-', 1, 10 + 22*nM));
for j = 1:numel(nAll)
    fprintf('  %7.1e', hAll(j));
    for m = 1:nM
        if j == 1, pStr = '-'; else, pStr = sprintf('%.2f', p(j-1,m)); end
        fprintf(' |  %9.2e  %5s', e(j,m), pStr);
    end
    fprintf('\n');
end
fprintf('(Euler: rad 1, explicitni podhodnocuje, implicitni nadhodnocuje');
if lichobeznik, fprintf('; lichobeznik: rad 2'); end
fprintf(')\n\n');
fprintf('  Implicitni Euler: max |Newton - primy vzorec| = %.1e\n\n', max(dQ));

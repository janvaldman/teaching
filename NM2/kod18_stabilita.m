% Stabilita: tuha uloha y' = -50*(y - cos(x)), y(0) = 0 na [0,1]
% Presne reseni rychle (e^{-50x}) prejde do pomaleho reseni ~ cos(x).
lichobeznik = false;                     % prepinac: true = pocitat i implicitni lichobeznikovou metodu

lambda = -50;
f = @(x,y) lambda*(y - cos(x));                        % prava strana
yExact = @(x) 2500/2501*cos(x) + 50/2501*sin(x) - 2500/2501*exp(-50*x);
hAll = [0.04 0.02 0.01];                               % delky kroku

names = {'expl. Euler', 'impl. Euler', 'lichobeznik'};
nM = 2 + lichobeznik;                                  % pocet vypisovanych metod
fprintf('\n  %5s %7s', 'h', 'h*lam');
for m = 1:nM, fprintf(' |  %11s', names{m}); end
fprintf('\n%s\n', repmat('-', 1, 15 + 16*nM));
for j = 1:numel(hAll)
    h = hAll(j); n = round(1/h); x = h*(0:n);
    yE = zeros(1,n+1); yI = yE; yT = yE;
    for i = 1:n
        yE(i+1) = yE(i) + h*f(x(i),yE(i));                         % explicitni Euler
        % implicitni metody: f je linearni v y, rovnici pro y_{i+1} vyresime primo
        yI(i+1) = (yI(i) - h*lambda*cos(x(i+1)))/(1 - h*lambda);   % implicitni Euler
        if lichobeznik
            yT(i+1) = (yT(i) + h/2*(f(x(i),yT(i)) - lambda*cos(x(i+1))))/(1 - h*lambda/2); % lichobeznik
        end
    end
    e = max(abs([yE; yI; yT] - yExact(x)), [], 2);     % maximalni chyba na [0,1]
    fprintf('  %5.2f %7.1f', h, h*lambda);
    for m = 1:nM, fprintf(' |  %11.2e', e(m)); end
    fprintf('\n');

    if j == 1                                          % graf pro nejvetsi krok
        figure(1)
        xx = linspace(0,1,400);
        hp = plot(xx, yExact(xx), 'k-', x, yI, 's-'); hold on
        if lichobeznik
            hp = [hp; plot(x, yT, '^-', x, yE, 'o-')];
            legend('presne reseni', 'implicitni Euler', 'lichobeznik', 'explicitni Euler', ...
                   'Location', 'southwest')
        else
            hp = [hp; plot(x, yE, 'o-')];
            legend('presne reseni', 'implicitni Euler', 'explicitni Euler', 'Location', 'southwest')
        end
        set(hp, 'LineWidth', 2)                        % tlustsi cary
        hold off; ylim([-1 2]); grid on; xlabel('x'); ylabel('y')
        title(sprintf('h = %.2f, h*lambda = %.1f', h, h*lambda))
    end
end
fprintf('(explicitni Euler je stabilni jen pro |1 + h*lambda| < 1, tj. h < 2/50 = 0.04)\n\n');

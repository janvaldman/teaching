clear; close all; clc;

% Metoda strelby pro okrajovou ulohu  y'' = 3/2*y^2,  y(0) = 4,  y(1) = 1
% Hledame mu = y'(0) tak, aby reseni pocatecni ulohy splnilo y(1) = 1.
% Soustava prvniho radu pro Y = (y, y'):  y' = z,  z' = 3/2*y^2.
F = @(x,Y) [Y(2); 1.5*Y(1)^2];          % prava strana soustavy
n = 200; h = 1/n; x = h*(0:n);          % RK4 s pevnym krokem na [0,1]

% Strela: jedna pocatecni uloha pro dane mu, vraci y(1) - 1
for start = [-4 -6; -30 -34]'           % dve dvojice pocatecnich odhadu
    mu = start'; G = zeros(1,2);
    for k = 1:2
        Y = [4; mu(k)];
        for i = 1:n
            k1 = F(x(i), Y); k2 = F(x(i)+h/2, Y+h/2*k1);
            k3 = F(x(i)+h/2, Y+h/2*k2); k4 = F(x(i+1), Y+h*k3);
            Y = Y + h/6*(k1 + 2*k2 + 2*k3 + k4);
        end
        G(k) = Y(1) - 1;
    end
    fprintf('\n  %3s  %14s  %12s\n', 'k', 'mu_k', 'y(1) - 1');
    fprintf('  %3d  %14.8f  %12.4e\n', 0, mu(1), G(1));
    fprintf('  %3d  %14.8f  %12.4e\n', 1, mu(2), G(2));
    for it = 2:20                       % secnova metoda pro G(mu) = 0
        muNew = mu(2) - G(2)*(mu(2) - mu(1))/(G(2) - G(1));
        Y = [4; muNew];
        for i = 1:n
            k1 = F(x(i), Y); k2 = F(x(i)+h/2, Y+h/2*k1);
            k3 = F(x(i)+h/2, Y+h/2*k2); k4 = F(x(i+1), Y+h*k3);
            Y = Y + h/6*(k1 + 2*k2 + 2*k3 + k4);
        end
        mu = [mu(2) muNew]; G = [G(2) Y(1) - 1];
        fprintf('  %3d  %14.8f  %12.4e\n', it, mu(2), G(2));
        if abs(G(2)) < 1e-10, break; end
    end
end
fprintf('\n(pro mu = -8 je presne reseni y(x) = 4/(1+x)^2)\n\n');

% Graf trajektorii pro nekolik hodnot mu
figure(1); hold on
for mu = [-4 -8 -16 -35.858549]
    Y = zeros(2,n+1); Y(:,1) = [4; mu];
    for i = 1:n
        k1 = F(x(i), Y(:,i)); k2 = F(x(i)+h/2, Y(:,i)+h/2*k1);
        k3 = F(x(i)+h/2, Y(:,i)+h/2*k2); k4 = F(x(i+1), Y(:,i)+h*k3);
        Y(:,i+1) = Y(:,i) + h/6*(k1 + 2*k2 + 2*k3 + k4);
    end
    plot(x, Y(1,:), 'LineWidth', 1.5)
end
plot([0 1], [4 1], 'ko', 'MarkerFaceColor', 'k')
hold off; grid on; xlabel('x'); ylabel('y')
legend('\mu = -4', '\mu = -8', '\mu = -16', '\mu = -35.86', 'okrajove podminky', 'Location', 'southwest')
title('Metoda strelby')

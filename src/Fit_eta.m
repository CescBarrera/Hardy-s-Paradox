%% S6 - eta < 1: fitting the annihilation to the Lundeen-Steinberg data
% The measured weak values (Lundeen & Steinberg, PRL 102, 020404 (2009)) are
% not exactly 1, 0, -1. Their "annihilation" (a two-photon switch) only
% works 85 +- 3 % of the times. Here we ask: with our model of partial
% annihilation, |u_-u_+> -> sqrt(eta)|Gamma> + tau|u_-u_+>,
% tau = sqrt(1-eta) exp(i phi), which eta and phi reproduce the data?
%
% Same conventions as the other codes (hbar = 1, electron first,
% path basis [ uu, uw, wu, ww ]). Symmetric beam splitters (alpha = beta).

clear; clc;

%% 1) Measured weak values (real parts) and their errors
names = {'u-', 'w-', 'u+', 'w+', 'u-u+', 'u-w+', 'w-u+', 'w-w+'};
data  = [ 0.926, -0.078, 0.924, 0.087, 0.245, 0.641, 0.719, -0.759 ];
err   = [ 0.015,  0.020, 0.024, 0.023, 0.068, 0.083, 0.074,  0.083 ];
J     = 5:8;                               % joint occupations
alpha = 1/sqrt(2);

%% 2) The ideal model (eta = 1) against the data
Wid = weak_model(alpha, 1, 0);
fprintf('%-6s %10s %10s %10s\n', 'Occ.', 'Measured', 'Ideal', 'Pull');
for k = 1:8
    fprintf('%-6s %10.3f %10.3f %10.1f\n', names{k}, data(k), Wid(k), ...
            (data(k) - Wid(k))/err(k));
end
chi2id = sum(((data(J) - Wid(J))./err(J)).^2);
fprintf('chi^2 of the ideal model (joint values, 4 points): %.1f\n\n', chi2id);

%% 3) chi^2 map in the (eta, phi) plane (joint values)
etas = linspace(0.3, 1, 281);
phis = linspace(0, 2*pi, 361);
chi2 = zeros(numel(phis), numel(etas));
for a = 1:numel(etas)
    for b = 1:numel(phis)
        W = weak_model(alpha, etas(a), phis(b));
        chi2(b, a) = sum(((data(J) - W(J))./err(J)).^2);
    end
end

%% 4) Fit with phi = pi, and with phi = 0
chiPi   = @(e) chi2_joint(alpha, e, pi, data, err, J);
[etaFit, chiMin] = fminbnd(chiPi, 0.3, 1);
% 1-sigma interval: chi^2 = chi^2_min + 1
etaLo = fzero(@(e) chiPi(e) - chiMin - 1, [0.3   etaFit]);
etaHi = fzero(@(e) chiPi(e) - chiMin - 1, [etaFit 1   ]);
[eta0, chi0] = fminbnd(@(e) chi2_joint(alpha, e, 0, data, err, J), 0.01, 1);

fprintf('Fit with phi = pi:  eta = %.3f  (+%.3f / -%.3f),  chi^2 = %.2f for 3 dof\n', ...
        etaFit, etaHi-etaFit, etaFit-etaLo, chiMin);
fprintf('Switch efficiency quoted in the experiment: 0.85 +- 0.03\n');
fprintf('Best fit with phi = 0:  eta = %.3f,  chi^2 = %.1f  (cannot fit)\n\n', eta0, chi0);

%% 5) Completeness check (sums that must be 1 in any pure-state model)
fprintf('Completeness sums (model: exactly 1 for any eta, phi):\n');
fprintf('  u- + w-          = %.3f\n', data(1)+data(2));
fprintf('  u+ + w+          = %.3f\n', data(3)+data(4));
fprintf('  sum of the joint = %.3f\n', sum(data(J)));

%% 6) Figures
Wfit = weak_model(alpha, etaFit, pi);

figure('Position', [80 100 1150 400]);

subplot(1,2,1);
contourf(etas, phis/pi, log10(chi2), 30, 'LineColor', 'none'); hold on;
contour(etas, phis/pi, chi2, chiMin + [1 4], 'k', 'LineWidth', 1.1);
plot(etaFit, 1, 'wp', 'MarkerSize', 14, 'MarkerFaceColor', 'w');
xline(0.85, 'w--', 'LineWidth', 1.2);
cb = colorbar;  cb.Label.String = 'log_{10} \chi^2';
xlabel('\eta');  ylabel('\phi / \pi');
title('\chi^2 of the joint weak values');

subplot(1,2,2);
x = 1:8;
errorbar(x, data, err, 'ko', 'MarkerFaceColor', 'k', 'LineWidth', 1.2); hold on;
plot(x, Wid,  's', 'MarkerSize', 9, 'LineWidth', 1.4);
plot(x, Wfit, 'd', 'MarkerSize', 9, 'LineWidth', 1.4);
yline(0, ':');  grid on;
set(gca, 'XTick', x, 'XTickLabel', names);  xlim([0.5 8.5]);
ylabel('weak value');
legend('measured', 'ideal (\eta = 1)', sprintf('fit (\\eta = %.2f, \\phi = \\pi)', etaFit), ...
       'Location', 'southwest');
title('Lundeen-Steinberg data vs model');

%% Local functions
function W = weak_model(alpha, eta, phi)
    % Real parts of the 8 weak values (same calculation as Weak_values.m)
    beta = sqrt(1 - alpha^2);
    tau  = sqrt(1-eta)*exp(1i*phi);
    psi  = [alpha; 1i*beta];
    Pre  = kron(psi, psi);   Pre(1) = tau*Pre(1);
    D    = [beta; -1i*alpha];
    Phi  = kron(D, D);
    Pu = [1 0; 0 0];  Pw = [0 0; 0 1];  I2 = eye(2);
    ops = { kron(Pu,I2), kron(Pw,I2), kron(I2,Pu), kron(I2,Pw), ...
            kron(Pu,Pu), kron(Pu,Pw), kron(Pw,Pu), kron(Pw,Pw) };
    den = Phi'*Pre;
    W = zeros(1, 8);
    for k = 1:8
        W(k) = real((Phi'*ops{k}*Pre) / den);
    end
end

function c = chi2_joint(alpha, eta, phi, data, err, J)
    W = weak_model(alpha, eta, phi);
    c = sum(((data(J) - W(J))./err(J)).^2);
end

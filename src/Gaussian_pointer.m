%% S3 - Gaussian pointer: from weak to strong measurement
% We couple a pointer (position q, momentum p) to an occupation projector
% A with the EXACT unitary U = exp(-i g A (x) p), postselect the system on
% <D_- D_+| and look at where the pointer ends up.
%
%   weak coupling   (g << sigma):  <q>/g -> Re(A_w)
%   strong coupling (g >> sigma):  <q>/g -> ordinary conditional probability
%
% Same conventions as S1, S2 and the paper (hbar = 1).
% 4-dim path basis: [ uu, uw, wu, ww ]  (electron first)

clear; clc;

%% Parameters
alpha = 1/sqrt(2);
eta   = 1;
phi   = 0;
sigma = 1;                       % width of the pointer (std of |xi(q)|^2)

%% 1) Preselection and postselection (exactly as in S2)
[Pre, Phi] = hardy_states(alpha, eta, phi);

%% 2) Pointer: grid in q, momentum grid for the FFT, initial Gaussian
N  = 2^13;
q  = linspace(-20, 30, N+1);  q(end) = [];     % periodic grid
dq = q(2) - q(1);
p  = 2*pi/(N*dq) * [0:N/2-1, -N/2:-1];         % momenta in FFT order
xi = (2*pi*sigma^2)^(-1/4) * exp(-q.^2/(4*sigma^2));   % <q>=0, Var(q)=sigma^2

%% 3) Observable: pair in the outer paths, Pi_{w-w+}
% All our projectors are diagonal in the path basis, so we only need their
% eigenvalue (0 or 1) on each basis state.
lam  = [0 0 0 1];                % Pi_{w-w+}
Aw   = (Phi' * (lam(:).*Pre)) / (Phi' * Pre);
a    = Phi' * ((1-lam(:)).*Pre); % amplitude of the part the pointer does NOT feel
b    = Phi' * (lam(:).*Pre);     % amplitude of the part that moves the pointer
strongLimit = abs(b)^2 / (abs(a)^2 + abs(b)^2);

fprintf('Observable: Pi_{w-w+}   weak value A_w = %.4f%+.4fi\n', real(Aw), imag(Aw));
fprintf('Strong-coupling limit of <q>/g = %.4f\n\n', strongLimit);

%% 4) Sweep the coupling strength
gs   = logspace(-2, 1, 80) * sigma;
qNum = zeros(size(gs));  qAn = zeros(size(gs));  Pps = zeros(size(gs));
for n = 1:numel(gs)
    g = gs(n);
    f = pointer_after(Pre, Phi, lam, g, xi, p);    % postselected pointer state
    w = abs(f).^2;
    Pps(n)  = sum(w)*dq;                           % probability of (D-,D+)
    qNum(n) = sum(q.*w)*dq / Pps(n);
    % Analytic result for a Gaussian pointer (overlap of the two Gaussians)
    x = exp(-g^2/(8*sigma^2));
    qAn(n) = (abs(b)^2*g + real(conj(a)*b)*g*x) / ...
             (abs(a)^2 + abs(b)^2 + 2*real(conj(a)*b)*x);
end

fprintf('%8s %12s %12s %12s\n', 'g/sigma', '<q>/g num', '<q>/g an', 'P(D-,D+)');
for gshow = [0.01 0.1 0.5 1 2 5 10]
    [~, n] = min(abs(gs/sigma - gshow));
    fprintf('%8.2f %12.4f %12.4f %12.4f\n', gs(n)/sigma, qNum(n)/gs(n), qAn(n)/gs(n), Pps(n));
end
fprintf('Max |numerical - analytic| in <q>/g: %.1e\n\n', max(abs(qNum - qAn)./gs));

%% 5) The other joint occupations (for comparison in the figure)
labelsJ = {'u_-u_+', 'u_-w_+  (= w_-u_+)', 'w_-w_+'};
lamsJ   = {[1 0 0 0], [0 1 0 0], [0 0 0 1]};
qJ      = zeros(numel(lamsJ), numel(gs));
for j = 1:numel(lamsJ)
    for n = 1:numel(gs)
        f = pointer_after(Pre, Phi, lamsJ{j}, gs(n), xi, p);
        w = abs(f).^2;
        qJ(j, n) = (sum(q.*w)*dq / (sum(w)*dq)) / gs(n);
    end
end

%% 6) Figure 1: <q>/g and postselection probability vs coupling
figure('Position', [100 100 900 380]);

subplot(1,2,1);
semilogx(gs/sigma, qJ(1,:), 'LineWidth', 1.4); hold on;
semilogx(gs/sigma, qJ(2,:), 'LineWidth', 1.4);
semilogx(gs/sigma, qJ(3,:), 'LineWidth', 2.2);
semilogx(gs/sigma, qAn./gs, 'k:', 'LineWidth', 1.2);
yline(real(Aw), '--', 'Re A_w = -1');
yline(strongLimit, '--', sprintf('strong limit = %.2f', strongLimit));
grid on; xlabel('g / \sigma'); ylabel('\langle q\rangle / g');
legend([labelsJ, {'analytic (w_-w_+)'}], 'Location', 'west');
title('Pointer shift after postselection on (D_-, D_+)');

subplot(1,2,2);
semilogx(gs/sigma, Pps, 'LineWidth', 1.8); grid on;
yline(1/16, '--', '1/16 (no measurement)');
xlabel('g / \sigma'); ylabel('P(D_-, D_+)');
title('Measuring \Pi_{w_-w_+} disturbs the interference');

%% 7) Figure 2: the pointer itself, weak vs strong
figure('Position', [100 550 900 330]);
gPlot = [0.3 5]*sigma;
for j = 1:2
    f = pointer_after(Pre, Phi, lam, gPlot(j), xi, p);
    w = abs(f).^2;  w = w/(sum(w)*dq);
    subplot(1,2,j);
    plot(q, abs(xi).^2, 'k--', 'LineWidth', 1.2); hold on;
    plot(q, w, 'LineWidth', 1.8);
    xline(0, ':'); xline(gPlot(j), ':');
    xlim([-5 5+gPlot(j)]); grid on;
    xlabel('q'); ylabel('|\xi(q)|^2');
    legend('before', 'after postselection', 'Location', 'northeast');
    title(sprintf('g/\\sigma = %.1f', gPlot(j)/sigma));
end

%% 8) Complex weak value: check the momentum formula of the paper
% delta<q> = g Re(A_w)   and   delta<p> = 2 g Im(A_w) Var(p)
[PreC, PhiC] = hardy_states(alpha, 0.5, pi/2);
AwC  = (PhiC' * (lam(:).*PreC)) / (PhiC' * PreC);
g    = 0.01*sigma;
f    = pointer_after(PreC, PhiC, lam, g, xi, p);
w    = abs(f).^2;
qm   = sum(q.*w)/sum(w);
wp   = abs(fft(f)).^2;   pm = sum(p.*wp)/sum(wp);
wp0  = abs(fft(xi)).^2;  varp = sum(p.^2.*wp0)/sum(wp0);   % = 1/(4 sigma^2)
fprintf('Complex case (eta = 0.5, phi = pi/2), g/sigma = %.2f:\n', g/sigma);
fprintf('  Re A_w = %.4f   <q>/g             = %.4f\n', real(AwC), qm/g);
fprintf('  Im A_w = %.4f   <p>/(2 g Var(p))  = %.4f\n', imag(AwC), pm/(2*g*varp));

%% Local functions
function [Pre, Phi] = hardy_states(alpha, eta, phi)
    % Preselection (surviving state, not normalized) and postselection ket
    beta = sqrt(1 - alpha^2);
    tau  = sqrt(1-eta)*exp(1i*phi);
    psi  = [alpha; 1i*beta];
    Pre  = kron(psi, psi);   Pre(1) = tau*Pre(1);
    D    = [beta; -1i*alpha];
    Phi  = kron(D, D);
end

function f = pointer_after(Pre, Phi, lam, g, xi, p)
    % Exact evolution with U = exp(-i g A (x) p) for A diagonal in the path
    % basis (eigenvalues lam), followed by postselection on <Phi|.
    % On each basis state k, U shifts the pointer by g*lam(k):
    % exp(-i g lam p) xi(q) = xi(q - g lam), done exactly with the FFT.
    xiF = fft(xi);
    f   = zeros(size(xi));
    for k = 1:4
        shifted = ifft(xiF .* exp(-1i*p*g*lam(k)));
        f = f + conj(Phi(k)) * Pre(k) * shifted;
    end
end

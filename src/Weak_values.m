%% S2 - Numerical weak values in Hardy's paradox
% Computes the weak values of the path occupations
%   A_w = <Phi|A|Psi> / <Phi|Psi>
% with
%   preselection  |Psi> : surviving state right after the interaction
%                         (before the second beam splitters)
%   postselection <Phi| : joint detection in (D-, D+), written in the path basis
%
% Same conventions as S1 and the paper:
%   |psi> = alpha|u> + i*beta|w>,  |D> = beta|u> - i*alpha|w>
%   |u_-u_+> -> sqrt(eta)|Gamma> + tau|u_-u_+>,  tau = sqrt(1-eta)*exp(i*phi)
%   4-dim path basis: [ uu, uw, wu, ww ]  (electron first)

clear; clc;

%% Parameters (ideal symmetric case)
alpha = 1/sqrt(2);
beta  = sqrt(1 - alpha^2);
eta   = 1;
phi   = 0;
tau   = sqrt(1-eta)*exp(1i*phi);

%% 1) Preselection: surviving state after the interaction
% The Gamma component is left out: it is orthogonal to any postselection
% in which both particles are detected, so it never contributes.
psi = [alpha; 1i*beta];
Pre = kron(psi, psi);          % [uu; uw; wu; ww] before the interaction
Pre(1) = tau*Pre(1);           % only the uu component is changed
% Not normalized on purpose: any constant cancels in A_w.

%% 2) Postselection: <D_- D_+| in the path basis
D   = [beta; -1i*alpha];       % |D> in the {u, w} basis
Phi = kron(D, D);              % ket |D_- D_+>; the bra is Phi'

%% 3) Occupation projectors
Pu = [1 0; 0 0];               % |u><u|  -> "is it in the inner path?"
Pw = [0 0; 0 1];               % |w><w|  -> "is it in the outer path?"
I2 = eye(2);

ops = { kron(Pu, I2), kron(Pw, I2), ...    % electron in u_- / w_-
        kron(I2, Pu), kron(I2, Pw), ...    % positron in u_+ / w_+
        kron(Pu, Pu), kron(Pu, Pw), ...    % pair in u_-u_+ / u_-w_+
        kron(Pw, Pu), kron(Pw, Pw) };      % pair in w_-u_+ / w_-w_+
names = {'u-', 'w-', 'u+', 'w+', 'u-u+', 'u-w+', 'w-u+', 'w-w+'};

%% 4) Weak values
den = Phi'*Pre;                           % <Phi|Psi>
W   = zeros(numel(ops), 1);
for k = 1:numel(ops)
    W(k) = (Phi'*ops{k}*Pre) / den;
end

% Analytic results from the paper
W_an = [ 1; 0; 1; 0; tau/(tau-1); 1/(1-tau); 1/(1-tau); 1/(tau-1) ];

fprintf('alpha^2 = %.3f, eta = %.3f, phi = %.3f\n\n', alpha^2, eta, phi);
fprintf('Denominator <Phi|Psi> = %.4f%+.4fi   analytic alpha^2 beta^2 (tau-1) = %.4f%+.4fi\n', ...
        real(den), imag(den), real(alpha^2*beta^2*(tau-1)), imag(alpha^2*beta^2*(tau-1)));
fprintf('|<Phi|Psi>|^2 = %.4f  (= P(D-,D+) of S1)\n\n', abs(den)^2);

fprintf('%-8s %20s %20s\n', 'Occup.', 'Numerical', 'Analytic');
for k = 1:numel(ops)
    fprintf('%-8s %10.4f%+9.4fi %10.4f%+9.4fi\n', names{k}, ...
            real(W(k)), imag(W(k)), real(W_an(k)), imag(W_an(k)));
end
fprintf('\n');

%% 5) Consistency checks
% Completeness: the four joint projectors add up to the identity
fprintf('Sum of the four joint weak values = %.4f  (must be 1)\n', real(sum(W(5:8))));
% Linearity: Pi_u- = Pi_u-u+ + Pi_u-w+
fprintf('(u-u+) + (u-w+) = %.4f   vs  (u-) = %.4f\n', real(W(5)+W(6)), real(W(1)));
% Weak values do NOT multiply (the preselection is entangled)
fprintf('(u-)*(u+) = %.4f   vs  (u-u+) = %.4f\n', real(W(1)*W(3)), real(W(5)));
% Normalization does not matter
Wn = (Phi'*ops{8}*(Pre/norm(Pre))) / (Phi'*(Pre/norm(Pre)));
fprintf('(w-w+) with normalized preselection = %.4f\n\n', real(Wn));

%% 6) Comparison with ordinary expectation values (no postselection)
% Without postselection the occupations are ordinary probabilities, in [0,1].
PreN = Pre/norm(Pre);
fprintf('%-8s %12s %12s\n', 'Occup.', '<A> (no PS)', 'A_w (D-D+)');
for k = 5:8
    fprintf('%-8s %12.4f %12.4f\n', names{k}, real(PreN'*ops{k}*PreN), real(W(k)));
end
fprintf('\n');

%% 7) Random test of the analytic formulas
N = 1000;  maxErr = 0;
for n = 1:N
    a = sqrt(rand);  e = rand;  f = 2*pi*rand;
    [Wnum, Wa] = hardy_weak(a, e, f);
    maxErr = max(maxErr, max(abs(Wnum - Wa)));
end
fprintf('Max error numerical vs analytic over %d random parameter sets: %.1e\n', N, maxErr);

%% 8) Figure: joint weak values as a function of eta (phi = 0)
etas = linspace(0.2, 1, 200);
Wj   = zeros(4, numel(etas));
for n = 1:numel(etas)
    Wtmp = hardy_weak(alpha, etas(n), 0);
    Wj(:, n) = real(Wtmp(5:8));
end
figure;
plot(etas, Wj(1,:), 'LineWidth', 1.6); hold on;
plot(etas, Wj(2,:), 'LineWidth', 1.6);
plot(etas, Wj(4,:), 'LineWidth', 1.6);
plot(etas, Wj(4,:)+2*Wj(2,:)+Wj(1,:), 'LineWidth', 1.6);
yline(0, ':'); grid on;
xlabel('\eta'); ylabel('Re(weak value)');
legend('u_-u_+', 'u_-w_+ = w_-u_+', 'w_-w_+', 'Total weak measure value', 'Location', 'best');
title('Joint weak occupations for the postselection (D_-, D_+), \phi = 0');

%% Local function
function [W, W_an] = hardy_weak(alpha, eta, phi)
    beta = sqrt(1 - alpha^2);
    tau  = sqrt(1-eta)*exp(1i*phi);
    psi  = [alpha; 1i*beta];
    Pre  = kron(psi, psi);  Pre(1) = tau*Pre(1);
    Phi  = kron([beta; -1i*alpha], [beta; -1i*alpha]);
    Pu = [1 0; 0 0];  Pw = [0 0; 0 1];  I2 = eye(2);
    ops = { kron(Pu,I2), kron(Pw,I2), kron(I2,Pu), kron(I2,Pw), ...
            kron(Pu,Pu), kron(Pu,Pw), kron(Pw,Pu), kron(Pw,Pw) };
    den = Phi'*Pre;
    W = zeros(8, 1);
    for k = 1:8
        W(k) = (Phi'*ops{k}*Pre) / den;
    end
    W_an = [ 1; 0; 1; 0; tau/(tau-1); 1/(1-tau); 1/(1-tau); 1/(tau-1) ];
end

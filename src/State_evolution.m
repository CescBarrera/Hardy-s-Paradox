%% S1 - State evolution in Hardy's paradox
% Builds the state of the electron-positron pair step by step
% BS1 -> interaction (annihilation channel Gamma) -> BS2 / detectors
% and computes the detection probabilities.
%
% Conventions (same as the paper):
%   single particle after BS1:  |psi> = alpha|u> + i*beta|w>
%   detectors:                  |C> = alpha|u> + i*beta|w>
%                               |D> = beta|u>  - i*alpha|w>
%   interaction:                |u_-u_+> -> sqrt(eta)|Gamma> + tau|u_-u_+>,
%                               tau = sqrt(1-eta)*exp(i*phi)
%   two-particle kets: electron first, positron second.
%
% 5-dim basis used everywhere:
%   path basis:     [ uu, uw, wu, ww, Gamma ]
%   detector basis: [ CC, CD, DC, DD, Gamma ]

clear; clc;

%% Parameters (ideal symmetric case)
alpha = 1/sqrt(2);
beta  = sqrt(1 - alpha^2);
eta   = 1;          % annihilation probability
phi   = 0;          % phase of the non-annihilating part

%% 1) State after the first beam splitters
psi  = [alpha; i*beta];          % single particle in {u, w}
Psi0 = [kron(psi, psi); 0];       % electron (x) positron, no Gamma yet

% Separability check: coefficient matrix M0(i,j) = <i_- j_+|Psi0>
M0 = reshape(Psi0(1:4), 2, 2).';
fprintf('Before the interaction: det(M0) = %.2e  (0 -> separable)\n\n', abs(det(M0)));

%% 2) Interaction in the middle lane
% Acts only on the {uu, Gamma} block. We complete it to a unitary
% (the second column never matters, Gamma starts empty).
tau   = sqrt(1-eta)*exp(1i*phi);
U_int = eye(5);
U_int([1 5],[1 5]) = [ tau,        -sqrt(eta);
                       sqrt(eta),   conj(tau) ];
Psi1 = U_int*Psi0;

%% 3) Second beam splitters: change to the detector basis
C = [alpha;  i*beta];
D = [beta;  -i*alpha];
T = [C D]';                       % rows <C| and <D|  (' = conjugate transpose)
U_det = blkdiag(kron(T, T), 1);   % Gamma is left untouched
Psif  = U_det*Psi1;

%% 4) Probabilities (Born rule)
P = abs(Psif).^2;
labels = {'(C-,C+)', '(C-,D+)', '(D-,C+)', '(D-,D+)', 'Gamma'};

% Analytic results from the paper
P_an = [ abs(alpha^4*tau + 2*alpha^2*beta^2 + beta^4)^2;
         abs(alpha^3*beta*(tau-1))^2;
         abs(alpha^3*beta*(tau-1))^2;
         alpha^4*beta^4*abs(tau-1)^2;
         eta*alpha^4 ];

fprintf('alpha^2 = %.3f, eta = %.3f, phi = %.3f\n', alpha^2, eta, phi);
fprintf('%-10s %12s %12s %10s\n', 'Outcome', 'Numerical', 'Analytic', 'x16');
for k = 1:5
    fprintf('%-10s %12.6f %12.6f %10.4f\n', labels{k}, P(k), P_an(k), 16*P(k));
end
fprintf('%-10s %12.6f\n\n', 'Total', sum(P));

% Probability conditioned on survival
P_surv = 1 - P(5);
fprintf('P(D-,D+ | surv) = %.6f   (1/12 = %.6f)\n\n', P(4)/P_surv, 1/12);

%% 5) Entanglement of the surviving state
Ms = reshape(Psif(1:4), 2, 2).' / sqrt(P_surv);
detM_an = alpha^2*beta^2*(tau-1)/(1-eta*alpha^4);
fprintf('After the interaction: det(M) = %.6f%+.6fi   analytic: %.6f%+.6fi\n', ...
        real(det(Ms)), imag(det(Ms)), real(detM_an), imag(detM_an));
fprintf('Concurrence C = 2|det M| = %.4f\n\n', 2*abs(det(Ms)));

%% 6) Sanity checks
fprintf('Unitarity errors: interaction %.1e, detectors %.1e\n', ...
        norm(U_int'*U_int - eye(5)), norm(U_det'*U_det - eye(5)));

% Random test of the analytic formulas for general parameters
N = 1000;  maxErr = 0;
for n = 1:N
    a = sqrt(rand);  b = sqrt(1-a^2);  e = rand;  f = 2*pi*rand;
    [Pn, Pa] = hardy_probs(a, b, e, f);
    maxErr = max(maxErr, max(abs(Pn - Pa)));
end
fprintf('Max error numerical vs analytic over %d random parameter sets: %.1e\n', N, maxErr);

%% Local function (same steps as above, compact)
function [P, P_an] = hardy_probs(alpha, beta, eta, phi)
    psi  = [alpha; 1i*beta];
    Psi0 = [kron(psi, psi); 0];
    tau  = sqrt(1-eta)*exp(1i*phi);
    U    = eye(5);
    U([1 5],[1 5]) = [tau, -sqrt(eta); sqrt(eta), conj(tau)];
    T    = [[alpha; 1i*beta], [beta; -1i*alpha]]';
    Psif = blkdiag(kron(T, T), 1)*U*Psi0;
    P    = abs(Psif).^2;
    P_an = [ abs(alpha^4*tau + 2*alpha^2*beta^2 + beta^4)^2;
             abs(alpha^3*beta*(tau-1))^2;
             abs(alpha^3*beta*(tau-1))^2;
             alpha^4*beta^4*abs(tau-1)^2;
             eta*alpha^4 ];
end
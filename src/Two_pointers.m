%% S4 - Two pointers: joint weak values from correlations (Lundeen-Steinberg style)
% Pointer 1 measures an occupation of the electron (A), pointer 2 an
% occupation of the positron (B). After postselecting on <D_- D_+| we look
% at the correlation <q1 q2> of the two pointers. To second order in g
% (Resch & Steinberg):
%
%     <q1 q2> = (g^2/2) * Re[ (AB)_w + conj(A_w) * B_w ]
%
% so the joint weak value is recovered as
%
%     Re (AB)_w = 2<q1 q2>/g^2 - Re[ conj(A_w) * B_w ]
%
% where A_w and B_w are read from each pointer separately (position for the
% real part, momentum for the imaginary part, as in Gaussian_pointer.m).
%
% Same conventions as the other codes (hbar = 1, electron first,
% path basis [ uu, uw, wu, ww ]).

clear; clc;

%% Parameters
alpha = 1/sqrt(2);
eta   = 1;
phi   = 0;
sigma = 1;                     % width of both pointers

%% 1) Preselection and postselection
[Pre, Phi] = hardy_states(alpha, eta, phi);

%% 2) Pointer grid (the same for both pointers)
N  = 2^10;
q  = linspace(-10, 15, N+1);  q(end) = [];
dq = q(2) - q(1);
p  = 2*pi/(N*dq) * [0:N/2-1, -N/2:-1];
xi = (2*pi*sigma^2)^(-1/4) * exp(-q.^2/(4*sigma^2));
xiF  = fft(xi);
varp = sum(p.^2 .* abs(xiF).^2) / sum(abs(xiF).^2);       % = 1/(4 sigma^2)

%% 3) Single-particle occupations as eigenvalues on [uu, uw, wu, ww]
Ue = [1 1 0 0];   We = 1 - Ue;     % electron in u_- / w_-
Up = [1 0 1 0];   Wp = 1 - Up;     % positron in u_+ / w_+

pairs  = { {Ue, Up}, {Ue, Wp}, {We, Up}, {We, Wp} };
names  = {'u-u+', 'u-w+', 'w-u+', 'w-w+'};

%% 4) Joint weak values for a weak coupling
g = 0.05*sigma;
fprintf('alpha^2 = %.3f, eta = %.3f, phi = %.3f,  g/sigma = %.3f\n\n', alpha^2, eta, phi, g/sigma);
fprintf('%-6s %9s %9s %12s %12s %12s %12s\n', 'Joint', 'Re A_w', 'Re B_w', ...
        '<q1><q2>/g2', '2<q1q2>/g2', 'Recovered', 'Exact');
for j = 1:4
    lam = pairs{j}{1};   mu = pairs{j}{2};
    [Aw, Bw, q12] = two_pointer(Pre, Phi, lam, mu, g, xiF, p, q, varp);
    ABrec = 2*q12/g^2 - real(conj(Aw)*Bw);
    ABex  = (Phi' * ((lam.*mu).' .* Pre)) / (Phi' * Pre);
    fprintf('%-6s %9.4f %9.4f %12.4f %12.4f %12.4f %12.4f\n', names{j}, ...
            real(Aw), real(Bw), real(Aw)*real(Bw), 2*q12/g^2, ABrec, real(ABex));
end
fprintf('\n');

%% 5) Sweep of the coupling strength
gs   = logspace(-2, 0.5, 30) * sigma;
ABg  = zeros(4, numel(gs));
q1g  = zeros(1, numel(gs));   q12g = zeros(1, numel(gs));
for n = 1:numel(gs)
    for j = 1:4
        lam = pairs{j}{1};   mu = pairs{j}{2};
        [Aw, Bw, q12, q1] = two_pointer(Pre, Phi, lam, mu, gs(n), xiF, p, q, varp);
        ABg(j, n) = 2*q12/gs(n)^2 - real(conj(Aw)*Bw);
        if j == 1                       % keep the signals of (Pi_u-, Pi_u+) for panel 2
            q1g(n) = q1;  q12g(n) = q12;
        end
    end
end

%% 6) Figure
figure('Position', [100 100 900 380]);

subplot(1,2,1);
semilogx(gs/sigma, ABg(1,:), 'LineWidth', 1.4); hold on;
semilogx(gs/sigma, ABg(2,:), 'LineWidth', 1.4);
semilogx(gs/sigma, ABg(4,:), 'LineWidth', 2.2);
grid on;  ylim([-1.6 1.6]);
xlabel('g / \sigma');  ylabel('Recovered Re (AB)_w');
legend('u_-u_+', 'u_-w_+ = w_-u_+', 'w_-w_+', 'Location', 'southwest');
title('Joint weak values from \langle q_1 q_2\rangle');

subplot(1,2,2);
loglog(gs/sigma, abs(q1g), 'LineWidth', 1.6); hold on;
loglog(gs/sigma, abs(q12g), 'LineWidth', 1.6);
grid on;
xlabel('g / \sigma');  ylabel('signal');
legend('|\langle q_1\rangle|  (\propto g)', '|\langle q_1 q_2\rangle|  (\propto g^2)', ...
       'Location', 'southeast');
title('Size of the signals (\Pi_{u_-} and \Pi_{u_+} pointers)');

%% 7) Complex case: the correction term with imaginary parts
[PreC, PhiC] = hardy_states(alpha, 0.5, pi/2);
fprintf('Complex case (eta = 0.5, phi = pi/2), g/sigma = %.3f\n', g/sigma);
fprintf('%-6s %12s %12s\n', 'Joint', 'Recovered', 'Exact Re');
for j = 1:4
    lam = pairs{j}{1};   mu = pairs{j}{2};
    [Aw, Bw, q12] = two_pointer(PreC, PhiC, lam, mu, g, xiF, p, q, varp);
    ABrec = 2*q12/g^2 - real(conj(Aw)*Bw);
    ABex  = (PhiC' * ((lam.*mu).' .* PreC)) / (PhiC' * PreC);
    fprintf('%-6s %12.4f %12.4f\n', names{j}, ABrec, real(ABex));
end

%% Local functions
function [Pre, Phi] = hardy_states(alpha, eta, phi)
    beta = sqrt(1 - alpha^2);
    tau  = sqrt(1-eta)*exp(1i*phi);
    psi  = [alpha; 1i*beta];
    Pre  = kron(psi, psi);   Pre(1) = tau*Pre(1);
    D    = [beta; -1i*alpha];
    Phi  = kron(D, D);
end

function [Aw, Bw, q12, q1] = two_pointer(Pre, Phi, lam, mu, g, xiF, p, q, varp)
    % Exact evolution exp(-i g A p1) exp(-i g B p2) with A, B diagonal in the
    % path basis (eigenvalues lam, mu), followed by postselection on <Phi|.
    % On each basis state k pointer 1 moves g*lam(k) and pointer 2 g*mu(k),
    % so the final two-pointer state is a sum of products of shifted Gaussians.
    N = numel(q);
    f = zeros(N, N);                              % f(i,j) <-> (q1_i, q2_j)
    for k = 1:4
        s1 = ifft(xiF .* exp(-1i*p*g*lam(k)));    % pointer 1 shifted
        s2 = ifft(xiF .* exp(-1i*p*g*mu(k)));     % pointer 2 shifted
        f  = f + conj(Phi(k)) * Pre(k) * (s1(:) * s2(:).');
    end
    W   = abs(f).^2;   nW = sum(W(:));
    q1  = (q * sum(W, 2)) / nW;                   % <q1>
    q2  = (sum(W, 1) * q.') / nW;                 % <q2>
    q12 = (q * W * q.') / nW;                     % <q1 q2>
    % momenta of each pointer (Fourier transform along its own dimension)
    wp1 = sum(abs(fft(f, [], 1)).^2, 2);  p1 = (p * wp1) / sum(wp1);
    wp2 = sum(abs(fft(f, [], 2)).^2, 1);  p2 = (wp2 * p.') / sum(wp2);
    % single weak values read from each pointer
    Aw = q1/g + 1i*p1/(2*g*varp);
    Bw = q2/g + 1i*p2/(2*g*varp);
end

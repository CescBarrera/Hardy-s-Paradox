%% S5 - Monte Carlo: how many runs do we need to see the -1?
% We simulate the experiment run by run. In each run the pair goes through
% the interferometers with a weak pointer coupled to Pi_{w-w+}, and ends in
% one of the outcomes (C-C+, C-D+, D-C+, D-D+) or annihilates (Gamma).
% Only the runs that end in (D-,D+) are kept, and the weak value is
% estimated as the mean pointer reading divided by g.
%
% "Resolving the -1" means: the estimate is negative by at least 3 standard
% errors, which is impossible for any ordinary probability (always >= 0).
%
% Same conventions as the other codes (hbar = 1, electron first,
% path basis [ uu, uw, wu, ww ]).

clear; clc;
rng(1);                                   % reproducible random numbers

%% Parameters
alpha  = 1/sqrt(2);
eta    = 1;
phi    = 0;
sigma  = 1;                               % pointer width
lam    = [0 0 0 1];                       % observable: Pi_{w-w+}
nSigma = 3;                               % "resolved" = nSigma std errors below 0

%% 1) States and detector basis
beta = sqrt(1 - alpha^2);
tau  = sqrt(1-eta)*exp(1i*phi);
psi  = [alpha; 1i*beta];
Pre  = kron(psi, psi);   Pre(1) = tau*Pre(1);         % surviving state
C = [alpha; 1i*beta];    D = [beta; -1i*alpha];
TT = kron([C D]', [C D]');                            % rows: <CC|,<CD|,<DC|,<DD|

%% 2) Pointer grid
N  = 2^12;
q  = linspace(-10, 15, N+1);  q(end) = [];
dq = q(2) - q(1);
p  = 2*pi/(N*dq) * [0:N/2-1, -N/2:-1];
xi = (2*pi*sigma^2)^(-1/4) * exp(-q.^2/(4*sigma^2));

%% 3) What one run looks like, for several couplings
gList = [0.05 0.1 0.2 0.5 1]*sigma;
fprintf('%8s %10s %10s %10s %14s %14s\n', 'g/sigma', 'P(D-D+)', '<q>/g', 'std(q)', ...
        'runs needed', 'kept (D-D+)');
for g = gList
    [P, qDD, ~] = run_distribution(Pre, TT, lam, g, xi, p, q, dq);
    m = sum(q.*qDD)*dq;   s = sqrt(sum((q-m).^2.*qDD)*dq);
    % standard error of <q>/g after n kept runs: s/(g sqrt(n))
    % resolved when |m/g| = nSigma * s/(g sqrt(n))  ->  n = (nSigma s/m)^2
    nKept = (nSigma*s/m)^2;
    fprintf('%8.2f %10.4f %10.4f %10.4f %14.0f %14.0f\n', g/sigma, P(4), m/g, s, ...
            nKept/P(4), nKept);
end
fprintf('\n');

%% 4) One long experiment (g = 0.1 sigma, 10^6 runs)
g = 0.1*sigma;
[P, qDD, cdf] = run_distribution(Pre, TT, lam, g, xi, p, q, dq);
Nrun  = 1e6;
outc  = sample_outcomes(P, Nrun);         % outcome of every run (1..5)
nDD   = sum(outc == 4);
qs    = sample_pointer(cdf, q, dq, nDD);  % pointer readings of the kept runs
est   = mean(qs)/g;   se = std(qs)/sqrt(nDD)/g;
fprintf('One experiment, g/sigma = %.2f, %d runs:\n', g/sigma, Nrun);
fprintf('  kept (D-,D+): %d  (%.4f of the runs)\n', nDD, nDD/Nrun);
fprintf('  weak value estimate: %.3f +- %.3f\n\n', est, se);

%% 5) Many experiments for each number of runs
Ns = round(logspace(2, 5.5, 15));
M  = 100;                                 % experiments per point
gPow = [0.05 0.1 0.2]*sigma;
fracRes = zeros(numel(gPow), numel(Ns));
estMean = zeros(1, numel(Ns));  estStd = zeros(1, numel(Ns));
for a = 1:numel(gPow)
    [Pa, ~, cdfa] = run_distribution(Pre, TT, lam, gPow(a), xi, p, q, dq);
    for n = 1:numel(Ns)
        e = nan(M, 1);  resolved = 0;
        for r = 1:M
            o  = sample_outcomes(Pa, Ns(n));
            k  = sum(o == 4);
            if k < 2, continue; end
            x  = sample_pointer(cdfa, q, dq, k);
            e(r) = mean(x)/gPow(a);
            seR  = std(x)/sqrt(k)/gPow(a);
            resolved = resolved + (e(r) + nSigma*seR < 0);
        end
        fracRes(a, n) = resolved/M;
        if abs(gPow(a) - 0.1*sigma) < 1e-12
            estMean(n) = mean(e, 'omitnan');  estStd(n) = std(e, 'omitnan');
        end
    end
end

%% 6) Figure
figure('Position', [80 100 1250 370]);

% (a) the pointer readings of the kept runs
subplot(1,3,1);
h1 = histogram(qs, 80, 'Normalization', 'pdf', 'EdgeColor', 'none'); hold on;
h2 = plot(q, abs(xi).^2, 'k--', 'LineWidth', 1.2);
xline(0, ':');
h3 = xline(mean(qs), 'r', 'LineWidth', 1.4);
xlim([-4 4]);  grid on;
xlabel('pointer reading q');  ylabel('density');
legend([h1 h2 h3], 'kept runs', 'pointer before', 'mean of the kept runs', 'Location', 'northeast');
title(sprintf('g/\\sigma = %.1f: shift %.3f, width %.2f', g/sigma, mean(qs), std(qs)));

% (b) the estimate converging to -1
subplot(1,3,2);
sDD = std(qs);
errorbar(Ns, estMean, estStd, 'o', 'LineWidth', 1.2); hold on;
set(gca, 'XScale', 'log');
plot(Ns, -1 + sDD./(g*sqrt(Ns*P(4))), 'k--');
plot(Ns, -1 - sDD./(g*sqrt(Ns*P(4))), 'k--');
yline(-1, ':');  yline(0, '-');
ylim([-4 2]);  grid on;
xlabel('total number of runs');  ylabel('estimated weak value');
legend('mean \pm std of 100 experiments', 'expected spread', 'Location', 'southeast');
title('g/\sigma = 0.1');

% (c) probability of resolving the -1
subplot(1,3,3);
semilogx(Ns, fracRes, '-o', 'LineWidth', 1.3); grid on;
xlabel('total number of runs');  ylabel('fraction of experiments with A_w < 0 at 3\sigma');
legend(arrayfun(@(x) sprintf('g/\\sigma = %.2f', x), gPow/sigma, 'UniformOutput', false), ...
       'Location', 'southeast');
title('How many runs to resolve the -1');

%% Local functions
function [P, qDD, cdf] = run_distribution(Pre, TT, lam, g, xi, p, q, dq)
    % Exact pointer states for each detector outcome after U = exp(-i g A p)
    % f_o(q) = sum_k <o|k> Pre(k) xi(q - g lam(k)),  o = CC, CD, DC, DD
    xiF = fft(xi);
    sh  = zeros(4, numel(q));
    for k = 1:4
        sh(k, :) = ifft(xiF .* exp(-1i*p*g*lam(k)));
    end
    P = zeros(1, 5);
    for o = 1:4
        fo   = (TT(o, :) .* Pre.') * sh;          % sum over k
        P(o) = sum(abs(fo).^2)*dq;
        if o == 4, fDD = fo; end
    end
    P(5) = 1 - sum(P(1:4));                       % annihilation (Gamma)
    qDD  = abs(fDD).^2 / (sum(abs(fDD).^2)*dq);   % pointer density given (D-,D+)
    cdf  = cumsum(qDD)*dq;  cdf = cdf/cdf(end);
end

function outc = sample_outcomes(P, n)
    % Outcome of each of n runs: 1 CC, 2 CD, 3 DC, 4 DD, 5 Gamma
    edges = [0 cumsum(P)];  edges(end) = 1;
    u = rand(n, 1);
    outc = ones(n, 1);
    for o = 2:5
        outc(u >= edges(o)) = o;
    end
end

function x = sample_pointer(cdf, q, dq, n)
    % Draw n pointer readings from the postselected density (inverse CDF)
    X = [0 cdf];   Y = [q(1)-dq q];
    [Xu, iu] = unique(X, 'last');
    x = interp1(Xu, Y(iu), rand(n, 1));
end

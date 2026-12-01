function [targets, info, time, sig] = chain_targets(chain, W, q0, qT, P)
%CHAIN_TARGETS  Targets of a safe-set chain from the planned crossing points.
%
%   [targets, info, time, sig] = chain_targets(chain, W, q0, qT, P)
%
%   chain    build_safe_chain output: N sets; the pair (S_i, S_{i+1})
%            belongs to crossing j = chain.crossing(i)
%   W        n x (M-1) planned crossing points, W(:,j) on facet j
%   q0, qT   n x 1 start and goal (goal = last target)
%   P        safe_chain_params (mu, sigma, kappa)
%
%   targets  n x N: targets(:,i), i < N = W(:,j) translated into
%            S_i ∩ S_{i+1} with margin mu (translate_waypoint) along the
%            planned polyline q0, W(:,1), ..., qT: pair (R_j, B_j) (i odd)
%            towards the PREVIOUS point (W(:,j-1) or q0: the ray must stay
%            in R_j, which it leaves at once towards the next point);
%            pair (B_j, R_{j+1}) (i even) towards the NEXT point (W(:,j+1)
%            or qT); targets(:,N) = qT
%   info     1 x N struct array of translate_waypoint info (tau, direction,
%            fallback, relaxed, mu, margin); info(N) describes the goal
%   time     wall-clock time [s]
%   sig      1 x (N-1) jump thresholds sigma_i = sigma mu_i/mu (= sigma
%            unless translate_waypoint relaxed the margin to mu_i < mu)

t0 = tic;
N = numel(chain.sets);  n = size(W, 1);
targets = zeros(n, N);  sig = zeros(1, N-1);
Wf = [q0(:) W qT(:)];                           % polyline: Wf(:, j+1) = W(:, j)
for i = 1:N-1
    j = chain.crossing(i);
    if mod(i, 2) == 1, xbar = Wf(:, j); else, xbar = Wf(:, j+2); end
    [targets(:, i), info(i)] = translate_waypoint(W(:, j), xbar, chain.sets([i i+1]), P.mu, P.kappa); %#ok<AGROW>
    sig(i) = P.sigma * info(i).mu / P.mu;
end
targets(:, N) = qT(:);
hT = lse_cbf(qT(:), chain.sets{N}.A, chain.sets{N}.b, P.kappa);
info(N) = struct('tau', 0, 'direction', zeros(n, 1), 'fallback', false, 'relaxed', false, ...
    'mu', P.mu, 'margin', hT);
if hT <= 0
    error('chain_targets:goal', 'The goal is not inside the LSE safe set of the last region (h = %.3g).', hT);
end
time = toc(t0);
end

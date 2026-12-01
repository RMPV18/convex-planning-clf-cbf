function [g, info] = translate_waypoint(w, xbar, sets, mu, kappa)
%TRANSLATE_WAYPOINT  Move a planned waypoint into the interior of the
%   intersection of adjacent safe convex sets.
%
%   [g, info] = translate_waypoint(w, xbar, sets, mu, kappa)
%
%   w      n x 1 planned waypoint (typically on a facet of the sets)
%   xbar   n x 1 waypoint to be reached after w (next crossing point or goal)
%   sets   cell of struct A, b (unit rows), e.g. {S_i, S_{i+1}}
%   mu     required margin: phi(g) = min_S h_S(g) >= mu (LSE CBFs)
%   kappa  LSE sharpness (safe_chain_params)
%
%   g = w + tau v with the smallest tau >= 0 reaching the margin:
%   1. v = (xbar - w)/|xbar - w|: g lies on the planned polyline w -> xbar,
%      as close to w as the margin allows (Matias & Silvestre Eqs. 42-44
%      with the synergy gap mu; phi is concave, so along a ray the
%      feasible tau form an interval: golden section for its maximiser,
%      then bisection on the increasing part).
%   2. If xbar = w, or the ray along v leaves the intersection before reaching mu, the
%      ray towards the Chebyshev centre x_c of the intersection is used
%      (info.fallback = true).
%   3. If phi(x_c) < mu (the intersection is too thin for mu), the margin
%      is relaxed to mu_eff = phi(x_c) and g = x_c (tau = |x_c - w|: no
%      search, phi(g) = mu_eff exactly; info.relaxed = true, warning); the
%      tracker must then use a jump threshold sigma_i < mu_eff
%      (chain_targets: sigma mu_eff/mu).
%
%   info: tau, direction (v used), fallback, relaxed, mu (margin enforced,
%   mu_eff if relaxed), margin (phi(g)).

w = w(:);  xbar = xbar(:);  n = numel(w);
phi = @(p) min(cellfun(@(S) lse_cbf(p, S.A, S.b, kappa), sets));
mk = @(tau, d, fb, rl, m) struct('tau', tau, 'direction', d, 'fallback', fb, ...
    'relaxed', rl, 'mu', m, 'margin', phi(w + tau * d));
if phi(w) >= mu
    g = w;  info = mk(0, zeros(n, 1), false, false, mu);  return
end
v = xbar - w;
ok = norm(v) > 1e-9;                            % xbar = w: no direction, use the fallback
if ok
    v = v / norm(v);
    [tau, ok] = ray_search(w, v, sets, phi, mu);
end
if ok
    g = w + tau * v;  info = mk(tau, v, false, false, mu);  return
end

% Fallback: direction to the Chebyshev centre of the intersection.
Aall = cell2mat(cellfun(@(S) S.A, sets(:), 'UniformOutput', false));
ball = cell2mat(cellfun(@(S) S.b, sets(:), 'UniformOutput', false));
lpo = optimoptions('linprog', 'Display', 'off');
[xc, ~, flag] = linprog([zeros(n, 1); -1], [Aall, ones(size(Aall, 1), 1)], ball, [], [], [], [], lpo);
if flag ~= 1
    error('translate_waypoint:empty', 'The safe sets have no common interior.');
end
xc = xc(1:n);
d = (xc - w) / max(norm(xc - w), eps);       % 0 if x_c = w
pc = phi(xc);
if pc < mu                                      % too thin: relax mu to phi(x_c), target x_c itself
    if pc <= 0
        error('translate_waypoint:margin', ['The LSE safe sets have no common point ' ...
            '(phi(x_c) = %.3g): increase kappa.'], pc);
    end
    warning('translate_waypoint:relaxed', ['Intersection too thin for mu = %.3g: ' ...
        'margin relaxed to phi(x_c) = %.3g.'], mu, pc);
    g = xc;  info = mk(norm(xc - w), d, true, true, pc);  return
end
[tau, ok] = ray_search(w, d, sets, phi, mu);
assert(ok, 'translate_waypoint:ray', 'Ray to the Chebyshev centre misses the margin %.3g.', mu);
g = w + tau * d;
info = mk(tau, d, true, false, mu);
end

% =========================================================================
function [tau, ok] = ray_search(w, d, sets, phi, mu)
% Smallest tau in [0, tmax] with phi(w + tau d) >= mu; phi concave along
% the ray; tmax = exit of the ray from the intersection (tau >= 0 by
% construction: the search interval starts at 0).
tmax = inf;
for k = 1:numel(sets)
    ad = sets{k}.A * d;  sl = sets{k}.b - sets{k}.A * w;
    pos = ad > 1e-12;
    if any(pos), tmax = min(tmax, max(0, min(sl(pos) ./ ad(pos)))); end
end
if ~isfinite(tmax)
    error('translate_waypoint:unbounded', 'The safe sets must be bounded.');
end
f = @(t) phi(w + t * d);
a = 0;  b = tmax;  gr = (sqrt(5) - 1) / 2;      % golden section: argmax of f
c1 = b - gr * (b - a);  c2 = a + gr * (b - a);  f1 = f(c1);  f2 = f(c2);
for it = 1:80
    if f1 < f2, a = c1; c1 = c2; f1 = f2; c2 = a + gr * (b - a); f2 = f(c2);
    else,       b = c2; c2 = c1; f2 = f1; c1 = b - gr * (b - a); f1 = f(c1);
    end
end
tbest = (a + b) / 2;
ok = f(tbest) >= mu;
tau = NaN;
if ~ok, return; end
lo = 0;  hi = tbest;                            % f increasing on [0, tbest]
for it = 1:80
    mid = (lo + hi) / 2;
    if f(mid) >= mu, hi = mid; else, lo = mid; end
end
tau = hi;
end

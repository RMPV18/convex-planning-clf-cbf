function [u, aux] = safe_chain_control_od(s, target, S, betaH, P)
%SAFE_CHAIN_CONTROL_OD  OPTIMAL-DECAY version of the main safe_chain_control
%   (copy; the only change is the optimal-decay CBF of the top level and the
%   matching backstepping rate alpha1).
%
%   [u, aux] = safe_chain_control_od(s, target, S, betaH, P)
%
%   s       [x; z] (2n x 1); plant xdot = z, zdot = f1(x, z) + u with the
%           drift f1 = P.drift (zero: double integrator; Clohessy-Wiltshire,
%           drag, ... for other models)
%   target  n x 1 active target x_hat, h_S(x_hat) > 0
%   S       struct A, b (unit rows): safe convex set {A x <= b}
%   betaH   backstepping CBF weight of the current mode (Matias & Silvestre Eq. 84)
%   P       safe_chain_params_od (od_p, od_theta added)
%
%   TOP LEVEL (xdot = v): SMOOTH Gaussian-centroid controller (Ong & Cortes
%   Thm 5.1 = Matias & Silvestre Eqs. 78-82 = Taylor et al. Eq. 73):
%     K_V = {v : a'v <= -2 gamma_bar V},  a = x - x_hat,  V = |a|^2/2
%     K_h = {v : g'v >= -omega alpha_bar h},  g = grad h_S (LSE CBF)
%     k = zeta(rho) (mu(K_V) + mu(K_h)) + (1 - zeta(rho)) mu(K_V ∩ K_h),
%     rho = cosine between the two constraint normals, zeta = UF Eq. 5,
%     mu = centroid under the Gaussian N(0, sig^2 I), sig = (gamma_bar /
%     uf_depth)|a| (positive definite: k is C^inf also at x_hat, where it
%     reduces to the linear CLF centroid; uf_depth = depth of the CLF
%     boundary in standard deviations; sig -> 0 recovers the CLF-CBF QP).
%     OPTIMAL DECAY (Ong et al., OD-CBF Eq. 13): omega is a second input
%     with Gaussian weight of cost p(omega - theta_d)^2/2, p = P.od_p,
%     theta_d = P.od_theta,
%     i.e. the centroid is taken in (v, sqrt(p)(omega - theta_d)); the
%     CBF row becomes g'v + omega alpha_bar h >= 0 (never collinear with the
%     CLF row while h > 0) and omega(x) is returned in aux.omega.
%   Centroid of one half-space: closed form (inverse Mills ratio); of two:
%   truncated bivariate normal (Tallis 1961) with bvn_cdf. The Jacobian
%   dk/dx is EXACT (forward-mode chain rule through the centroid, the LSE
%   Hessian and sig(x)); kdot = (dk/dx) z.
%   k satisfies both top-level conditions strictly (centroid of an open
%   convex set lies inside it) when K_V ∩ K_h ≠ ∅, which holds for
%   alpha_bar >= gamma_bar and h_S(x_hat) > 0 (safe_chain_params).
%   BACKSTEPPING (Matias & Silvestre Eqs. 72-77 = Taylor et al. Sec. V):
%     e = z - k(x),  V1 = V + |e|^2/(2 beta_v),  h1 = h_S - |e|^2/(2 betaH)
%     V1dot <= -gamma1 V1  <=>  e'u <= B_V = -beta_v(a'z + gamma1 V1) + e'(kdot - f1)
%     h1dot >= -alpha1 h1  <=>  e'u <= B_h =  betaH(g'z + alpha1 h1) + e'(kdot - f1)
%     gamma1 = 2 gamma_bar gamma1_ratio, alpha1 = alpha_bar alpha1_ratio
%     max(omega, theta_d) (>= omega alpha_bar: B_V, B_h >= 0 at e = 0);
%     same direction e, always jointly feasible: u = argmin |u|^2/2 s.t.
%     e'u <= min(B_V, B_h)  ->  u = (B/|e|^2) e if B < 0, else 0.
%
%   aux: h, h1, V, V1, k, J (dk/dx), omega, topViol (max violation of the
%   two top-level conditions; <= 0 expected), bsViol (e'u - B).

n = numel(target);
x = s(1:n);  z = s(n+1:2*n);
[kx, J, tq] = top_level(x, target, S, P);
if isempty(P.drift), f1 = zeros(n, 1); else, f1 = P.drift(x, z); end
kdot = J * z;
e = z - kx;  ee = e' * e;
V1 = tq.V + ee / (2 * P.beta_v);
h1 = tq.h - ee / (2 * betaH);
a1 = P.alpha_bar * P.alpha1_ratio * max(tq.omega, P.od_theta);
BV = -P.beta_v * (tq.gV' * z + 2 * P.gamma_bar * P.gamma1_ratio * V1) + e' * (kdot - f1);
Bh = betaH * (tq.gh' * z + a1 * h1) + e' * (kdot - f1);
B = min(BV, Bh);
if B >= 0 || ee < P.e_tol^2
    u = zeros(n, 1);
else
    u = (B / ee) * e;
end
topViol = max(tq.gV' * kx + 2 * P.gamma_bar * tq.V, -(tq.gh' * kx + tq.omega * P.alpha_bar * tq.h));
aux = struct('h', tq.h, 'h1', h1, 'V', tq.V, 'V1', V1, 'k', kx, 'J', J, 'omega', tq.omega, ...
    'topViol', topViol, 'bsViol', e' * u - B, 'zdot', f1 + u);
end

% =========================================================================
function [k, J, aux] = top_level(x, xh, S, P)
% Smooth Gaussian-centroid top-level controller and its exact Jacobian.
n = numel(x);
[h, g, H] = lse_cbf(x, S.A, S.b, P.kappa);
a = x - xh;  na = norm(a);
sb = P.gamma_bar / P.uf_depth;                  % sig = sb |a|
aux = struct('h', h, 'gh', g, 'V', 0.5 * na^2, 'gV', a, 'omega', P.od_theta);
if na < 1e-12                                   % at the target: k = -sb lam(-depth) a
    k = zeros(n, 1);  J = -sb * mills(-P.uf_depth) * eye(n);  return
end
m = n + 1;                                      % inputs (v, sqrt(p)(omega - theta_d))
sg = sb * na;  Dsg = sb * (a' / na);
[c1, Dc1, p1, Dp1] = halfspace([a; 0], [eye(n); zeros(1, n)], ...
    -P.gamma_bar * na^2, -2 * P.gamma_bar * a', sg, Dsg);
[mu1, Dmu1] = centroid1(c1, Dc1, p1, Dp1, sg, Dsg);
sp = sqrt(P.od_p);
P2 = -[g; P.alpha_bar * h / sp];  DP2 = -[H; P.alpha_bar * g' / sp];
q2 = P.alpha_bar * P.od_theta * h;  Dq2 = P.alpha_bar * P.od_theta * g';
if norm(P2) * sg < 1e-300 || q2 / (sg * norm(P2)) > 30
    ka = mu1;  Dka = Dmu1;                      % CBF row inactive (Gaussian mass ~1)
else
    [c2, Dc2, p2, Dp2] = halfspace(P2, DP2, q2, Dq2, sg, Dsg);
    [mu2, Dmu2] = centroid1(c2, Dc2, p2, Dp2, sg, Dsg);
    r = max(-1, min(1, p1' * p2));  Dr = p2' * Dp1 + p1' * Dp2;
    [zt, dzt] = blend(r);
    if zt == 1
        ka = mu1 + mu2;  Dka = Dmu1 + Dmu2;
    else
        [mu12, Dmu12] = centroid2(c1, Dc1, p1, Dp1, c2, Dc2, p2, Dp2, r, Dr, sg, Dsg, m);
        ka = zt * (mu1 + mu2) + (1 - zt) * mu12;
        Dka = (mu1 + mu2 - mu12) * (dzt * Dr) + zt * (Dmu1 + Dmu2) + (1 - zt) * Dmu12;
    end
end
k = ka(1:n);  J = Dka(1:n, :);
aux.omega = P.od_theta + ka(n+1) / sp;
end

function [c, Dc, ph, Dph] = halfspace(Pv, DP, q, Dq, sg, Dsg)
% Half-space {y : Pv'y <= q} in standard-deviation units: c = q/(sg |Pv|).
nP = norm(Pv);  ph = Pv / nP;
Dph = (eye(numel(Pv)) - ph * ph') * DP / nP;
DnP = ph' * DP;
c = q / (sg * nP);
Dc = (Dq - c * (nP * Dsg + sg * DnP)) / (sg * nP);
end

function [mu, Dmu] = centroid1(c, Dc, ph, Dph, sg, Dsg)
% Gaussian centroid of {ph'y <= sg c}: mu = -sg lam(c) ph.
l = mills(c);  dl = -l * (c + l);
mu = -sg * l * ph;
Dmu = -(ph * (l * Dsg + sg * dl * Dc) + sg * l * Dph);
end

function [mu, Dmu] = centroid2(c1, Dc1, p1, Dp1, c2, Dc2, p2, Dp2, r, Dr, sg, Dsg, m)
% Gaussian centroid of {p1'y <= sg c1} ∩ {p2'y <= sg c2} (Tallis):
% mu = -(sg/F)(m1 p1 + m2 p2), m_i = phi(c_i) Phi(t_i), F = Phi2(c1, c2; r).
wr = sqrt(max(1 - r^2, 0));
[m1, Dm1] = mterm(c1, Dc1, c2, Dc2, r, Dr, wr);
[m2, Dm2] = mterm(c2, Dc2, c1, Dc1, r, Dr, wr);
if wr < 1e-9                                    % r = -1: strip -c2 <= s <= c1
    F = max(normcdf(c1) - normcdf(-c2), 0);  f2 = 0;
else
    F = bvn_cdf(c1, c2, r);
    f2 = exp(-(c1^2 - 2 * r * c1 * c2 + c2^2) / (2 * wr^2)) / (2 * pi * wr);
end
if F <= 0
    error('safe_chain_control_od:incompatible', ...
        'Empty CLF-CBF intersection (alpha_bar < gamma_bar or target outside the safe set).');
end
DF = m1 * Dc1 + m2 * Dc2 + f2 * Dr;
M = m1 * p1 + m2 * p2;
mu = -(sg / F) * M;
DM = p1 * Dm1 + m1 * Dp1 + p2 * Dm2 + m2 * Dp2;
Dmu = -(M * (Dsg / F - (sg / F^2) * DF) + (sg / F) * DM);
assert(all(isfinite(Dmu(:))) && numel(mu) == m, 'safe_chain_control_od:centroid', 'Non-finite centroid Jacobian.');
end

function [mi, Dmi] = mterm(ci, Dci, cj, Dcj, r, Dr, wr)
% m_i = phi(c_i) Phi(t_i), t_i = (c_j - r c_i)/sqrt(1 - r^2), and its gradient.
pc = normpdf(ci);
if wr < 1e-9                                    % limit r -> -1: t_i -> sign(c_i + c_j) inf
    mi = pc * (ci + cj > 0);  Dmi = -ci * mi * Dci;  return
end
t = (cj - r * ci) / wr;
mi = pc * normcdf(t);
Dmi = -ci * mi * Dci;
pt = normpdf(t);
if pt > 0
    Dt = (Dcj - r * Dci - ci * Dr) / wr + (cj - r * ci) * r * Dr / wr^3;
    Dmi = Dmi + pc * pt * Dt;
end
end

function [z, dz] = blend(r)
% UF Eq. 5: z = 0 (r <= 0), 1/(1 + exp(1/r - 1/(1-r))) (0 < r < 1), 1 (r >= 1).
if r <= 0, z = 0; dz = 0; return; end
if r >= 1, z = 1; dz = 0; return; end
E = 1 / r - 1 / (1 - r);
if E > 700, z = 0; dz = 0; return; end
z = 1 / (1 + exp(E));
dz = z * (1 - z) * (1 / r^2 + 1 / (1 - r)^2);
end

function l = mills(c)
% Inverse Mills ratio phi(c)/Phi(c), stable for all c.
l = sqrt(2 / pi) / erfcx(-c / sqrt(2));
end

function chain = build_seed_chain(regionsV, seq)
%BUILD_SEED_CHAIN  ONLINE version: chain region, seed, region, ..., region
%   used ONLY to PLACE the targets (chain_targets), so that consecutive
%   targets are mutually visible. Copy of the main build_safe_chain with the
%   FIRI bridge replaced by its seed; the seeds are never CBF safe sets (the
%   ONLINE tracker builds its own FIRI sets around the state).
%
%   chain = build_seed_chain(regionsV, seq)
%
%   regionsV   cell of m_k x 2 vertex arrays: convex free-space regions
%              (free_space_decomposition); consecutive regions of seq
%              share a facet
%   seq        1 x M region indices traversed by the planned path
%
%   Seed of the facet F_j = R_{seq(j)} ∩ R_{seq(j+1)}: the quadrilateral
%   Q_j = conv(F'_j, m - e1 n, m + e2 n) (F'_j = F_j shrunk by 2% about its
%   midpoint m, as in build_safe_chain; n unit normal
%   from R_{seq(j)} to R_{seq(j+1)}, e1/e2 = 0.9 x the depth of each region
%   along -n/+n), as in build_safe_chain: convex, inside R_{seq(j)} ∪
%   R_{seq(j+1)} (obstacle-free), interior on both sides of F_j.
%
%   chain.sets      1 x (2M-1) cell of struct A, b (unit rows)
%   chain.kind      1 x (2M-1) cell of char: 'region' (odd i) | 'seed' (even i)
%   chain.crossing  1 x (2M-1) integers: crossing(i) = ceil(i/2) = index j of
%                   the facet F_j crossed by the pair (S_i, S_{i+1}),
%                   i = 1..2M-1 (the last entry is unused)
%   chain.facets    1 x (M-1) cell of 2 x 2 facet endpoints
%   chain.seeds     1 x (M-1) cell of 4 x 2 seed vertices
%   chain.time      wall-clock time of the construction

t0 = tic;
M = numel(seq);
regH = cell(1, M);
for k = 1:M
    cs = ConvexSet.polygon(regionsV{seq(k)});
    regH{k} = struct('A', cs.A, 'b', cs.b);
end
chain = struct('sets', {{}}, 'kind', {{}}, 'crossing', [], 'facets', {cell(1, M-1)}, ...
    'seeds', {cell(1, M-1)}, 'time', 0);
chain.sets{1} = regH{1};  chain.kind{1} = 'region';
for j = 1:M-1
    F = shared_facet(regionsV{seq(j)}, regionsV{seq(j+1)}, regH{j}, regH{j+1});
    m = mean(F, 1)';  tdir = F(2, :)' - F(1, :)';
    nrm = [-tdir(2); tdir(1)] / norm(tdir);
    if any(regH{j+1}.A * (m + 1e-6 * nrm) - regH{j+1}.b > 1e-12), nrm = -nrm; end   % n points a -> b
    e1 = 0.9 * depth(regH{j}, m, -nrm);  e2 = 0.9 * depth(regH{j+1}, m, nrm);
    Fs = m' + 0.98 * (F - m');                  % facet ends pulled 2% inwards: as in build_safe_chain
    Q = [Fs(1, :); (m - e1 * nrm)'; Fs(2, :); (m + e2 * nrm)'];
    chain.facets{j} = F;  chain.seeds{j} = Q;
    cs = ConvexSet.polygon(Q);
    chain.sets{end+1} = struct('A', cs.A, 'b', cs.b);  chain.kind{end+1} = 'seed'; %#ok<AGROW>
    chain.sets{end+1} = regH{j+1};                     chain.kind{end+1} = 'region'; %#ok<AGROW>
end
chain.crossing = ceil((1:numel(chain.sets)) / 2);
chain.time = toc(t0);
end

% =========================================================================
function F = shared_facet(Va, Vb, Ha, Hb)
% Endpoints of the common facet: vertices of either polygon lying in both.
tol = 1e-7;
P = [Va; Vb];
in = all(P * Ha.A' - Ha.b' <= tol, 2) & all(P * Hb.A' - Hb.b' <= tol, 2);
P = uniquetol(P(in, :), 1e-9, 'ByRows', true);
if size(P, 1) < 2
    error('build_seed_chain:facet', 'Consecutive regions do not share a facet.');
end
d = P(end, :) - P(1, :);
[~, i1] = min(P * d');  [~, i2] = max(P * d');
F = P([i1 i2], :);
if norm(F(2, :) - F(1, :)) < 1e-9
    error('build_seed_chain:facet', 'Consecutive regions touch at a single point.');
end
end

function t = depth(H, p, d)
% Largest t with p + t d in {A x <= b}.
ad = H.A * d;  sl = H.b - H.A * p;
t = min(sl(ad > 1e-12) ./ ad(ad > 1e-12));
end

function chain = build_safe_chain(regionsV, seq, obstacles, firiOpts, table)
%BUILD_SAFE_CHAIN  Offline chain of overlapping safe convex sets along a
%   region sequence: region, bridge, region, bridge, ..., region.
%
%   chain = build_safe_chain(regionsV, seq, obstacles)
%   chain = build_safe_chain(regionsV, seq, obstacles, firiOpts, table)
%
%   regionsV   cell of m_k x 2 vertex arrays: convex free-space regions
%              (free_space_decomposition); consecutive regions of seq share
%              a facet
%   seq        1 x M region indices traversed by the planned path
%   obstacles  cell of CONVEX obstacle pieces (convex_obstacle_pieces): the
%              obstacles FIRI must avoid (not inflated)
%   firiOpts   options of firi_polytope (default struct())
%   table      optional firi_bridge_table output: the bridge of each
%              crossing is looked up (computed offline, before planning)
%              instead of running FIRI here
%
%   For the facet F_j = R_{seq(j)} ∩ R_{seq(j+1)} the seed is the
%   quadrilateral Q_j = conv(F'_j, m - e1 n, m + e2 n) (F'_j = F_j shrunk by
%   2% about its midpoint m, so the seed does not touch an obstacle corner; n
%   unit normal, e1/e2 = 0.9 x the depth of each region along -n/+n): it is
%   convex, lies in R_{seq(j)} ∪ R_{seq(j+1)} (obstacle-free) and has
%   interior on both sides of F_j, so the bridge B_j = FIRI(Q_j) ⊇ Q_j
%   overlaps both regions with interior. (Inflating the obstacles by 0.02
%   instead of the 2% pull was tested: 92.6% vs 100% benchmark success,
%   FIRI could not separate some seeds from L-shape pieces.)
%   Bounding box of the FIRI inflation (Gonzalez-Garcia et al., PiP,
%   "Heuristic for Task-Informed Polytope Inflation"): the axis-aligned box
%   of the two adjacent regions, i.e. the box around their intersection F_j
%   spanned by the sets it joins (confines the inflation to the crossing).
%
%   chain.sets      1 x (2M-1) cell of struct A, b (unit rows)
%   chain.kind      1 x (2M-1) cell of char: 'region' (odd i) | 'bridge'
%                   (even i)
%   chain.crossing  1 x (2M-1) integers: chain.crossing(i) = ceil(i/2) = index
%                   j of the facet F_j crossed by the pair (S_i, S_{i+1}),
%                   i = 1..2M-1 (pairs 2j-1 = (R_j, B_j) and 2j = (B_j,
%                   R_{j+1}) both belong to F_j; the last entry is unused)
%   chain.facets    1 x (M-1) cell of 2 x 2 facet endpoints
%   chain.seeds     1 x (M-1) cell of seed vertices
%   chain.bridgesV  1 x (M-1) cell of bridge vertices (for plotting)
%   chain.firi      1 x (M-1) firi_polytope info
%   chain.time      wall-clock time of the construction

if nargin < 4 || isempty(firiOpts), firiOpts = struct(); end
if nargin < 5, table = []; end
t0 = tic;
M = numel(seq);
regH = cell(1, M);
for k = 1:M
    cs = ConvexSet.polygon(regionsV{seq(k)});
    regH{k} = struct('A', cs.A, 'b', cs.b);
end
chain = struct('sets', {{}}, 'kind', {{}}, 'crossing', [], 'facets', {cell(1, M-1)}, ...
    'seeds', {cell(1, M-1)}, 'bridgesV', {cell(1, M-1)}, 'firi', {cell(1, M-1)}, 'time', 0);
chain.sets{1} = regH{1};  chain.kind{1} = 'region';
for j = 1:M-1
    Va = regionsV{seq(j)};  Vb = regionsV{seq(j+1)};
    F = shared_facet(Va, Vb, regH{j}, regH{j+1});
    m = mean(F, 1)';  tdir = F(2, :)' - F(1, :)';
    nrm = [-tdir(2); tdir(1)] / norm(tdir);
    if any(regH{j+1}.A * (m + 1e-6 * nrm) - regH{j+1}.b > 1e-12), nrm = -nrm; end   % n points a -> b
    e1 = 0.9 * depth(regH{j}, m, -nrm);  e2 = 0.9 * depth(regH{j+1}, m, nrm);
    Fs = m' + 0.98 * (F - m');                  % facet ends pulled 2% inwards: obstacles are not inflated,
    Q = [Fs(1, :); (m - e1 * nrm)'; Fs(2, :); (m + e2 * nrm)'];   % so F's ends may touch them (FIRI needs a free seed)
    chain.facets{j} = F;  chain.seeds{j} = Q;
    if ~isempty(table)
        Bt = table.bridges{min(seq(j:j+1)), max(seq(j:j+1))};
        if isempty(Bt)
            error('build_safe_chain:table', 'No precomputed bridge for regions %d and %d.', seq(j), seq(j+1));
        end
        A = Bt.A;  b = Bt.b;  chain.firi{j} = Bt.firi;
    else
        V = [Va; Vb];
        boxA = [eye(2); -eye(2)];  boxb = [max(V, [], 1)'; -min(V, [], 1)'];
        [A, b, info] = firi_polytope(Q, obstacles, boxA, boxb, firiOpts);
        chain.firi{j} = info;
    end
    chain.bridgesV{j} = polytope_vertices_2d(A, b);
    chain.sets{end+1} = struct('A', A, 'b', b);  chain.kind{end+1} = 'bridge'; %#ok<AGROW>
    chain.sets{end+1} = regH{j+1};               chain.kind{end+1} = 'region'; %#ok<AGROW>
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
    error('build_safe_chain:facet', 'Consecutive regions do not share a facet.');
end
d = P(end, :) - P(1, :);
[~, i1] = min(P * d');  [~, i2] = max(P * d');
F = P([i1 i2], :);
if norm(F(2, :) - F(1, :)) < 1e-9
    error('build_safe_chain:facet', 'Consecutive regions touch at a single point.');
end
end

function t = depth(H, p, d)
% Largest t with p + t d in {A x <= b}.
ad = H.A * d;  sl = H.b - H.A * p;
t = min(sl(ad > 1e-12) ./ ad(ad > 1e-12));
end

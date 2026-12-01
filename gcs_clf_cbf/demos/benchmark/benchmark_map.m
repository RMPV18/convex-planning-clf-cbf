function M = benchmark_map(cfg, N, seed)
%BENCHMARK_MAP  Random 10 x 10 obstacle map of the gcs_clf_cbf benchmark.
%
%   M = benchmark_map(cfg, N, seed)
%
%   cfg   'scattered' : N random convex polygons (3-6 vertices, radius
%                       0.5-1.2), gaps >= 0.4
%         'nonconvex' : N random L-shapes (two touching rectangles, arms
%                       1-2.5, width 0.4-0.8, any rotation), gaps >= 0.4
%         'clutter'   : N random rotated rectangles (sides 0.6-1.2), gaps
%                       >= 0.25 (narrow passages)
%   N     number of obstacles (fewer if the rejection sampler runs out of
%         room after 4000 draws; M.N is the number placed)
%   seed  rng seed (maps are reproducible)
%
%   M: cfg, N, seed, bbox (4 x 2), obstacles (cell of m x 2 convex pieces;
%   an L-shape is two touching pieces), q0 in [0.3,1.7]^2, qT in
%   [8.3,9.7]^2, both at distance >= 0.8 from every obstacle, nPlaced.

rng(seed);
bbox = [0 0; 10 0; 10 10; 0 10];
q0 = 0.3 + 1.4 * rand(2, 1);  qT = 8.3 + 1.4 * rand(2, 1);
% Keep-out discs (a one-point polyshape is empty, so build the discs directly).
keep = union(nsidedpoly(48, 'Center', q0', 'Radius', 0.8), nsidedpoly(48, 'Center', qT', 'Radius', 0.8));
inner = polyshape([0.2 9.8 9.8 0.2], [0.2 0.2 9.8 9.8]);
switch cfg
    case {'scattered', 'nonconvex'}, gap = 0.4;
    case 'clutter',                  gap = 0.25;
    otherwise, error('benchmark_map:cfg', 'Unknown configuration "%s".', cfg);
end
obstacles = {};  placed = polyshape();  nP = 0;
for it = 1:4000
    if nP == N, break; end
    c = 0.5 + 9 * rand(1, 2);  th = 2 * pi * rand;  R = [cos(th) -sin(th); sin(th) cos(th)];
    switch cfg
        case 'scattered'
            k = randi([3 6]);  a = sort(2 * pi * rand(k, 1));  r = 0.5 + 0.7 * rand;
            V = r * [cos(a) sin(a)];  V = V(convhull(V), :);  V = V(1:end-1, :);
            pcs = {V * R' + c};
        case 'nonconvex'
            L1 = 1 + 1.5 * rand;  L2 = 1 + 1.5 * rand;  w = 0.4 + 0.4 * rand;
            A1 = [0 0; L1 0; L1 w; 0 w];  A2 = [0 0; w 0; w L2; 0 L2];
            pcs = {A1 * R' + c, A2 * R' + c};
        case 'clutter'
            sx = 0.6 + 0.6 * rand;  sy = 0.6 + 0.6 * rand;
            pcs = {[-sx -sy; sx -sy; sx sy; -sx sy] / 2 * R' + c};
    end
    p = polyshape();
    for q = 1:numel(pcs), p = union(p, polyshape(pcs{q})); end
    if area(subtract(p, inner)) > 0 || overlaps(p, keep) || ...
            (nP > 0 && overlaps(polybuffer(p, gap), placed))
        continue
    end
    obstacles = [obstacles, pcs]; %#ok<AGROW>
    placed = union(placed, p);  nP = nP + 1;
end
M = struct('cfg', cfg, 'N', N, 'seed', seed, 'bbox', bbox, 'obstacles', {obstacles}, ...
    'q0', q0, 'qT', qT, 'nPlaced', nP);
end

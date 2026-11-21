function T = firi_bridge_table(regionsV, neighbors, obstacles, firiOpts)
%FIRI_BRIDGE_TABLE  Offline FIRI intersection sets of EVERY pair of adjacent
%   regions (decomposition stage, before any planning).
%
%   T = firi_bridge_table(regionsV, neighbors, obstacles)
%   T = firi_bridge_table(regionsV, neighbors, obstacles, firiOpts)
%
%   regionsV   cell of m_k x 2 vertex arrays (free_space_decomposition)
%   neighbors  adjacency lists (adjacent_regions)
%   obstacles  convex obstacle pieces (convex_obstacle_pieces)
%   firiOpts   options of firi_polytope
%
%   T.bridges  K x K cell; T.bridges{i,j} (i < j, adjacent) = struct A, b
%              (FIRI polytope), V (vertices), firi (firi_polytope info);
%              built exactly as build_safe_chain builds the bridge of the
%              crossing R_i -> R_j
%   T.nSets    number of sets;  T.time  wall-clock time
%   Pass T to build_safe_chain(..., 'firi', firiOpts, T) to look the
%   bridges of a planned path up instead of computing them.

if nargin < 4, firiOpts = struct(); end
t0 = tic;
K = numel(regionsV);
T = struct('bridges', {cell(K)}, 'nSets', 0, 'time', 0);
for i = 1:K
    for j = neighbors{i}(neighbors{i} > i)
        c = build_safe_chain(regionsV, [i j], obstacles, 'firi', firiOpts);
        T.bridges{i, j} = struct('A', c.sets{2}.A, 'b', c.sets{2}.b, 'V', c.bridgesV{1}, 'firi', c.firi{1});
        T.nSets = T.nSets + 1;
    end
end
T.time = toc(t0);
end

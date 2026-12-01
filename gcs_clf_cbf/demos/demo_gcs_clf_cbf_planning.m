%% DEMO_GCS_CLF_CBF_PLANNING  Decomposition and planning stages of the GCS + CLF-CBF pipeline.
% 1. Decompose the free space of [0,10]^2 into convex regions
%    (free_space_decomposition, obstacles NOT inflated: safety is required
%    up to the obstacle boundaries; short obstacle edges enveloped,
%    minEdge), sort them from q0, find adjacencies and the FIRI bridge of
%    every adjacent pair (firi_bridge_table).
% 2. Build the intersection graph (build_intersection_graph): one vertex per
%    pair of adjacent regions, so the SPP in GCS returns the crossing
%    points between consecutive regions of a minimum-length path.
% 3. Safe-set chain along the region sequence (build_safe_chain).
% Check: the planned polyline does not cross an obstacle interior
% (path_clearance >= 0; it touches obstacle corners, distance 0, since
% nothing is inflated).
% Requires: YALMIP + a conic solver, Optimization Toolbox (linprog).

clear; clc;

q0 = [0.1; 0.2];
qT = [9.9; 9.9];
bbox = [0 0; 10 0; 10 10; 0 10];
obstacles = { [2 2; 4 2; 4 3; 2 3], ...                    % L-shape (part 1)
              [3 3; 3 5; 2 5; 2 3], ...                    % L-shape (part 2)
              [6 6; 8 6; 8 7; 6 7], ...                    % L-shape (part 1)
              [7 7; 7 9; 6 9; 6 7], ...                    % L-shape (part 2)
              [1 7; 2 7; 2.5 8; 2 9; 1 9; 0.5 8], ...      % convex hexagon
              [6 1; 8 1; 8 2; 6 2], ...                    % L-shape (part 1)
              [8 2; 8 3; 7 3; 7 2] };                      % L-shape (part 2)

minEdge = 0.1;                                  % vertex envelope of obstacle edges shorter than minEdge

%% Decomposition (offline, given to the system as input)
t0 = tic;
regions = sort_regions(free_space_decomposition(bbox, obstacles, minEdge), q0);
neighbors = adjacent_regions(regions);
regions_cs = cellfun(@(v) ConvexSet.polygon(v), regions, 'UniformOutput', false);
pieces = convex_obstacle_pieces(obstacles);
firiTable = firi_bridge_table(regions, neighbors, pieces);
tDecomp = toc(t0);

%% Planning (online): graph, shortest path, safe-set chain
t0 = tic;
g = build_intersection_graph(q0, qT, regions_cs, neighbors);
[path, positions, cost, info] = ShortestPathProblem(g, 's', 't').solve(false);
seq = intersection_path_regions(path, regions_cs, q0, qT);
chain = build_safe_chain(regions, seq, pieces, struct(), firiTable);
tPlan = toc(t0);
fprintf('Times: decomposition (offline) %.2f s | planning (online) %.2f s\n', tDecomp, tPlan);

clearance = path_clearance(positions, obstacles);
fprintf('Distance of the planned polyline to the obstacles: %.4f (-1 = crosses an obstacle)\n', clearance);
if clearance < 0
    warning('demo_gcs_clf_cbf_planning:collision', 'The planned polyline crosses an obstacle.');
end
fprintf('Path: %s | regions %s\n', strjoin(path, ' -> '), mat2str(seq));
fprintf('Relaxation cost (lower bound): %.4f\n', info.relaxation_cost);
fprintf('Restriction cost (feasible):   %.4f\n', info.restriction_cost);
fprintf('Optimality gap:                %.4e\n', info.optimality_gap);

%% Plot: all regions (grey), the sequence in colour, FIRI bridges dashed
figure('Color', 'w');
seqV = cellfun(@(S) polytope_vertices_2d(S.A, S.b), chain.sets, 'UniformOutput', false);
isBridge = strcmp(chain.kind, 'bridge');
labels = cell(1, numel(seqV));
labels(~isBridge) = num2cell(seq);
plot_safe_chain(obstacles, seqV, struct('others', {regions(setdiff(1:numel(regions), seq))}, ...
    'dashed', isBridge, 'labels', {labels}, 'crossings', positions, 'q0', q0, 'qT', qT, ...
    'box', [0 10 0 10]));
xlabel('x');  ylabel('y');
title(sprintf('%d regions; sequence %s (dashed: FIRI bridges); cost %.3f', ...
    numel(regions), mat2str(seq), cost));

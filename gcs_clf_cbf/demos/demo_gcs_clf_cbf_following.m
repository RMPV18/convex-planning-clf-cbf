%% DEMO_GCS_CLF_CBF_FOLLOWING  Full GCS + CLF-CBF pipeline (plan, then follow).
% Three stages, timed separately. Obstacles are NOT inflated: the safe sets
% touch the true obstacles and safety holds up to their boundaries (the LSE
% CBF h_S >= 0 keeps the state strictly inside each safe set).
% DECOMPOSITION (offline, on another machine; given to the system as input):
%   1. Decompose the free space (free_space_decomposition, short obstacle
%      edges enveloped) into convex regions and their adjacencies.
%   2. FIRI intersection sets (firi_bridge_table): one FIRI polytope (Wang
%      et al.) for EVERY pair of adjacent regions, seeded on their shared
%      facet and confined to their bounding box (Gonzalez-Garcia et al.
%      heuristic), so consecutive safe sets overlap. Not used by the planner.
% PLANNING (online, when the system is free):
%   3. Crossing points with the SPP on the intersection graph
%      (build_intersection_graph).
%   4. Safe-set chain along the path (build_safe_chain): region, FIRI set,
%      region, ..., the FIRI sets looked up in the table of step 2.
%   5. Targets (chain_targets/translate_waypoint): each crossing point moved
%      along the planned polyline (back along the incoming segment for the
%      pair region/bridge, forward along the outgoing one for bridge/region) into
%      the intersection of the two adjacent safe sets with margin mu (mu
%      relaxed to phi(x_c), with the jump threshold, where the intersection
%      is thin).
% TRACKING (online):
%   6. CLF-CBF backstepping tracker (smooth Gaussian-centroid top level,
%      exact Jacobian) with set-entry switching and after-next look-ahead
%      (double_integrator_safe_chain_clf_cbf).
% Verification: target margins, safety signals (h1, active-set margin,
% top-level and backstepping constraints), distance of the executed path
% to the TRUE obstacles (-1 = path through an obstacle), convergence.
% Requires: YALMIP + a conic solver, Optimization Toolbox.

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
P = safe_chain_params();
minEdge = 0.1;                                  % vertex envelope of obstacle edges shorter than minEdge

%% Decomposition (offline): regions and FIRI intersection sets
t0 = tic;
regions = sort_regions(free_space_decomposition(bbox, obstacles, minEdge), q0);
neighbors = adjacent_regions(regions);
regions_cs = cellfun(@(v) ConvexSet.polygon(v), regions, 'UniformOutput', false);
pieces = convex_obstacle_pieces(obstacles);
tRegions = toc(t0);
firiTable = firi_bridge_table(regions, neighbors, pieces);
tDecomp = tRegions + firiTable.time;

%% Planning (online): crossing points, chain lookup, targets
t0 = tic;
g = build_intersection_graph(q0, qT, regions_cs, neighbors);
[path, positions, cost, info] = ShortestPathProblem(g, 's', 't').solve(false);
[seq, keep] = intersection_path_regions(path, regions_cs, q0, qT);
W = positions(:, 2:end-1);  W = W(:, keep);  % crossing points, W(:,j) on facet j (touched-only facets dropped)
tSpp = toc(t0);
chain = build_safe_chain(regions, seq, pieces, struct(), firiTable);
[targets, tinfo, tTargets, sig] = chain_targets(chain, W, q0, qT, P);
tPlan = toc(t0);

%% Tracking (online)
out = double_integrator_safe_chain_clf_cbf(chain.sets, targets, q0, [0; 0], P, sig);

%% Report
clr = path_clearance(out.x, obstacles);
fprintf('---------Decomposition (offline)----------\n');
fprintf('Regions %d | FIRI sets %d | time: regions %.2f s + FIRI sets %.2f s = %.2f s\n', ...
    numel(regions), firiTable.nSets, tRegions, firiTable.time, tDecomp);
fprintf('---------Planning (online)----------\n');
fprintf('Path: %s | regions %s | cost %.4f | gap %.2e\n', strjoin(path, ' -> '), ...
    mat2str(seq), cost, info.optimality_gap);
fprintf('Time: SPP %.2f s + chain lookup %.3f s + targets %.3f s = %.2f s\n', ...
    tSpp, chain.time, tTargets, tPlan);
ti = tinfo(1:end-1);
fprintf(['Chain: %d safe sets | target margins min %.3f (mu %.2f), goal margin %.3f | ' ...
    'translations: along the polyline %d, Chebyshev fallback %d, relaxed mu %d, none needed %d\n'], ...
    numel(chain.sets), min([ti.margin]), P.mu, tinfo(end).margin, ...
    sum([ti.tau] > 0 & ~[ti.fallback]), sum([ti.fallback]), sum([ti.relaxed]), sum([ti.tau] == 0));
fprintf('---------Tracking (online)----------\n');
fprintf('Time %.2f s (simulation wall-clock) | arrival %.2f s | jumps %d/%d | converged %d | final error %.2e\n', ...
    out.wallTime, out.t(end), out.verification.nJumps, numel(chain.sets) - 1, ...
    out.verification.converged, out.verification.finalError);
fprintf('min h1 %.3e | min margin in active set %.3e | top-level viol %.2e | backstep viol %.2e\n', ...
    out.verification.minH1, out.verification.minMargin, out.verification.maxTopViolation, ...
    out.verification.maxBackstepViolation);
fprintf('Min distance of the executed path to the true obstacles: %.4f\n', clr);
if clr < 0
    warning('demo_gcs_clf_cbf_following:collision', 'Executed path enters a true obstacle.');
end

%% Plot: only the sequence (regions and FIRI bridges alike), path, jumps
figure('Color', 'w');
seqV = cellfun(@(S) polytope_vertices_2d(S.A, S.b), chain.sets, 'UniformOutput', false);
plot_safe_chain(obstacles, seqV, struct('x', out.x, 'jumps', out.jumps, 't', out.t, ...
    'targets', targets, 'crossings', positions, 'q0', q0, 'qT', qT, 'box', [0 10 0 10]));
xlabel('x');  ylabel('y');
title(sprintf('Safe-set chain (%d sets); x = jump, colour of the set entered', numel(chain.sets)));

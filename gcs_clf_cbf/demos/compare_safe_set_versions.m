%% COMPARE_SAFE_SET_VERSIONS  Main safe-chain tracker vs its secondary versions.
%   MAIN     intersection-graph SPP crossing points -> offline FIRI bridges
%            (build_safe_chain) -> targets on the planned polyline
%            (chain_targets) -> double_integrator_safe_chain_clf_cbf
%   MAIN-OD  MAIN with the optimal-decay CBF in the smooth top level
%            (optimal_decay/double_integrator_safe_chain_od_clf_cbf)
%   ONLINE   same SPP crossing points -> targets in the seed quadrilaterals
%            (online_firi/build_seed_chain, no FIRI) -> FIRI safe set computed
%            online at every mode (online_firi/double_integrator_online_firi_clf_cbf)
%   GCS      GcsMotionPlanner (gcs_pid) trajectory -> offline FIRI bridges along
%            its region sequence -> targets where the trajectory crosses the
%            q_hat hyperplanes (gcs_bezier/gcs_trajectory_targets) ->
%            double_integrator_safe_chain_clf_cbf
%   Same map (obstacles NOT inflated; short obstacle edges enveloped),
%   start, goal and controller parameters.
%   GUARANTEES (all versions use the smooth top level of safe_chain_control
%   or its optimal-decay copy =>
%   joint CLF-CBF backstepping of Taylor et al. Sec. V holds; h1 >= 0 kept
%   across jumps by the beta_h reset Eq. 84; finitely many jumps since i only
%   increases and every target lies in the next set with margin mu_i > sigma_i):
%   MAIN, MAIN-OD, GCS : safety of every active set + convergence to the goal.
%   ONLINE             : safety as above; convergence: the line-of-sight
%                        radius of each target pair is below the pair's
%                        clearance and the jump threshold below what the
%                        octagon around x guarantees (header of its tracker).
%   Times per stage: DECOMP offline (regions + FIRI sets of every adjacent
%   pair); PLAN online (SPP/GCS + chain lookup + targets); TRACK online
%   (simulation wall-clock; online FIRI included).
% Requires: YALMIP + a conic solver, Optimization Toolbox.

clear; clc;

q0 = [0.3; 0.4];  qT = [9.7; 9.6];  z0 = [0; 0];   % start/goal off the diagonal facets
bbox = [0 0; 10 0; 10 10; 0 10];  workspace = [0 10; 0 10];
obstacles = { [2 2; 4 2; 4 3; 2 3], [3 3; 3 5; 2 5; 2 3], ...      % L-shape
              [6 6; 8 6; 8 7; 6 7], [7 7; 7 9; 6 9; 6 7], ...      % L-shape
              [1 7; 2 7; 2.5 8; 2 9; 1 9; 0.5 8], ...              % hexagon
              [6 1; 8 1; 8 2; 6 2], [8 2; 8 3; 7 3; 7 2] };        % L-shape
P = safe_chain_params(struct('kappa', 80, 'mu', 0.15));
Pod = safe_chain_params_od(struct('kappa', 80, 'mu', 0.15));
minEdge = 0.1;                                  % vertex envelope of obstacle edges shorter than minEdge
onlineOpts = struct('delta', 0.1, 'boxPad', 2.0, 'dtCheck', 0.05);
gcsParams = struct('a', 1, 'b', 0, 'c', 0, 'eps', 1e-1, 'eta', 1, 'd', 3, 'vmax', 1, ...
    'hdotMin', 1e-1, 'v0', z0, 'vT', [0; 0], 'Tmax', 100, 'nSample', 200);
names = {'MAIN (offline FIRI)', 'MAIN-OD (opt. decay)', 'ONLINE (online FIRI)', 'GCS (Bezier)'};
R = struct('name', names, 'tDecomp', 0, 'tPlan', 0, 'tTrack', 0, 'tFiri', 0, ...
    'firiCalls', 0, 'nSets', 0, 'out', [], 'targets', [], 'setsV', [], 'ref', []);

%% Warm-up (untimed): first-call overheads of YALMIP, the solvers and the JIT
[regions, pieces, rcs, nbr] = decompose(bbox, obstacles, q0, minEdge);
seq = spp_plan(rcs, nbr, q0, qT);
build_safe_chain(regions, seq(1:2), pieces);

%% MAIN, MAIN-OD (same decomposition and plan)
t0 = tic;
[regions, pieces, rcs, nbr] = decompose(bbox, obstacles, q0, minEdge);
firiTable = firi_bridge_table(regions, nbr, pieces);
tDec = toc(t0);
t0 = tic;
[seq, W, pos] = spp_plan(rcs, nbr, q0, qT);
chain = build_safe_chain(regions, seq, pieces, struct(), firiTable);
tChain = toc(t0);
t0 = tic;
[tg, ~, ~, sig] = chain_targets(chain, W, q0, qT, P);
tTg = toc(t0);
setsV = cellfun(@(S) polytope_vertices_2d(S.A, S.b), chain.sets, 'UniformOutput', false);
[R(1:2).tDecomp] = deal(tDec);  [R(1:2).nSets] = deal(numel(chain.sets));
[R(1:2).setsV] = deal(setsV);  [R(1:2).ref] = deal(pos);
R(1).tPlan = tChain + tTg;  R(1).targets = tg;
R(1).out = double_integrator_safe_chain_clf_cbf(chain.sets, tg, q0, z0, P, sig);
R(2).tPlan = tChain + tTg;  R(2).targets = tg;
R(2).out = double_integrator_safe_chain_od_clf_cbf(chain.sets, tg, q0, z0, Pod, sig);
for k = 1:2, R(k).tTrack = R(k).out.wallTime; end

%% ONLINE
t0 = tic;
[regions, pieces, rcs, nbr] = decompose(bbox, obstacles, q0, minEdge);
R(3).tDecomp = toc(t0);
t0 = tic;
[seq, W, pos] = spp_plan(rcs, nbr, q0, qT);
chainSeed = build_seed_chain(regions, seq);     % target placement only
[R(3).targets, ~, ~, sigS] = chain_targets(chainSeed, W, q0, qT, P);
R(3).tPlan = toc(t0);
R(3).out = double_integrator_online_firi_clf_cbf(R(3).targets, pieces, workspace, q0, z0, P, onlineOpts, sigS);
R(3).tTrack = R(3).out.wallTime;  R(3).tFiri = R(3).out.firiTime;
R(3).firiCalls = R(3).out.firiCalls;  R(3).nSets = numel(R(3).out.sets);
R(3).setsV = R(3).out.setsV;  R(3).ref = pos;

%% GCS
t0 = tic;
regions = free_space_decomposition(bbox, obstacles, minEdge);
rcs = cellfun(@(v) ConvexSet.polygon(v), regions, 'UniformOutput', false);
firiTableG = firi_bridge_table(regions, adjacent_regions(regions), pieces);
R(4).tDecomp = toc(t0);
t0 = tic;
[gpath, ~, ~, ginfo] = GcsMotionPlanner(rcs, q0, qT, gcsParams).solve(false);
seqG = cellfun(@str2double, gpath(2:end-1));
chainG = build_safe_chain(regions, seqG, pieces, struct(), firiTableG);
[R(4).targets, ~, ~, sigG] = gcs_trajectory_targets(chainG, ginfo.trajectory.sample.q, qT, P);
R(4).tPlan = toc(t0);
R(4).nSets = numel(chainG.sets);
R(4).setsV = cellfun(@(S) polytope_vertices_2d(S.A, S.b), chainG.sets, 'UniformOutput', false);
R(4).ref = ginfo.trajectory.sample.q';
R(4).out = double_integrator_safe_chain_clf_cbf(chainG.sets, R(4).targets, q0, z0, P, sigG);
R(4).tTrack = R(4).out.wallTime;

%% Comparison table
fprintf('\n%-27s %9s | %8s | %8s %8s %5s | %4s %5s %7s %7s %7s %9s %8s %4s\n', 'version', ...
    'DECOMP[s]', 'PLAN[s]', 'TRACK[s]', 'firi[s]', 'calls', ...
    'sets', 'jumps', 'arrive', 'length', 'clear', 'min h1', 'max|u|', 'conv');
for k = 1:numel(R)
    o = R(k).out;  v = o.verification;
    L = sum(vecnorm(diff(o.x, 1, 2)));
    clr = path_clearance(o.x, obstacles);
    fprintf('%-27s %9.3f | %8.3f | %8.3f %8.3f %5d | %4d %5d %7.2f %7.3f %7.4f %9.2e %8.3f %4d\n', ...
        R(k).name, R(k).tDecomp, R(k).tPlan, R(k).tTrack, R(k).tFiri, R(k).firiCalls, ...
        R(k).nSets, v.nJumps, o.t(end), L, clr, v.minH1, max(vecnorm(o.u)), v.converged);
    if clr < 0
        warning('compare_safe_set_versions:collision', '%s: the executed path enters an obstacle.', R(k).name);
    end
end
fprintf(['DECOMP = regions + FIRI sets of all adjacent pairs (offline input); ' ...
    'PLAN = SPP/GCS + chain lookup + targets (online); TRACK = tracking wall-clock ' ...
    '(online FIRI included, firi = its share); clear = distance to the ' ...
    'obstacles (-1 = collision).\n']);

%% Plot (sequence sets only; bridges not distinguished)
figure('Color', 'w', 'Position', [60 60 1200 1000]);
for k = 1:numel(R)
    subplot(2, 2, k);
    o = R(k).out;
    plot_safe_chain(obstacles, R(k).setsV, struct('x', o.x, 'jumps', o.jumps, 't', o.t, ...
        'targets', R(k).targets, 'crossings', R(k).ref, 'q0', q0, 'qT', qT, 'box', [0 10 0 10]));
    title(sprintf('%s: arrival %.1f s', R(k).name, o.t(end)));
end

% =========================================================================
function [regions, pieces, rcs, nbr] = decompose(bbox, obstacles, q0, minEdge)
% Decomposition of MAIN and ONLINE (offline): free-space regions (short
% obstacle edges enveloped), their H-representations and adjacencies,
% convex obstacle pieces.
regions = sort_regions(free_space_decomposition(bbox, obstacles, minEdge), q0);
pieces = convex_obstacle_pieces(obstacles);
rcs = cellfun(@(v) ConvexSet.polygon(v), regions, 'UniformOutput', false);
nbr = adjacent_regions(regions);
end

function [seq, W, pos] = spp_plan(rcs, nbr, q0, qT)
% Planning of MAIN and ONLINE: SPP on the intersection graph; crossing
% points W, polyline pos = [q0 W qT] and region sequence seq.
g = build_intersection_graph(q0, qT, rcs, nbr);
[path, pos] = ShortestPathProblem(g, 's', 't').solve(false);
[seq, keep] = intersection_path_regions(path, rcs, q0, qT);
W = pos(:, 2:end-1);  W = W(:, keep);           % crossed facets only
end

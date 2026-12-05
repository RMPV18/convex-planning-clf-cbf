function [res, trace] = compare_track(M, tech, levels)
%COMPARE_TRACK  Plan and track one map with one technique at one or more
%   speed levels (double integrator, xddot = u, start and goal at rest) and
%   score every run.
%
%   [res, trace] = compare_track(M, tech, levels)
%
%   M       benchmark_map output (or comparison_scenarios): bbox (4 x 2),
%           obstacles (cell of m x 2 CONVEX pieces, not inflated), q0, qT
%           (2 x 1)
%   tech    'GCS-CLF-CBF' : SPP over the free-space decomposition, safe-set
%                           chain, CLF-CBF backstepping tracker (main version)
%           'GCS-PID'     : GcsMotionPlanner on the decomposition of the
%                           obstacles inflated by 0.25, track_gcs_pid
%                           (Kp 25, Ki 5, Kd 10, no input bound)
%           'DCP-PID'     : dcp_polygon_planner (N = 60, margin 0.15),
%                           pid_trajectory_tracker (Kp 25, Ki 2, Kd 10,
%                           |u| <= 10, double integrator: m = 1, c = 0);
%                           the bbox is given to it as 4 wall obstacles
%           gains and margins are the defaults of each technique's demo
%   levels  vector of speed levels, each 1 | 2 | 3 = slow | nominal | fast:
%           GCS-CLF-CBF gamma_bar = 0.5 | 1 | 2 (alpha_bar = 3 gamma_bar,
%             mu = 0.2, sigma = mu/3, kappa = 80; level 2 = tuned gains of
%             the gcs_clf_cbf benchmark)
%           GCS-PID     vmax = 0.5 | 1 | 2 (box limit per axis, min time)
%           DCP-PID     mean speed vbar = 0.5 | 1 | 2: horizon
%             T = 1.2 |qT - q0| / vbar, Ts = T/N, vmax = sqrt(2) vbar (the
%             2-norm bound implied by the GCS box limit)
%           Planned ONCE for GCS-CLF-CBF (targets do not depend on the
%           gains) and DCP-PID (vmax Ts is the same at every level, so the
%           points are the same; only the timing changes); GCS-PID replans
%           per level.
%
%   res: 1 x numel(levels) struct: tech, level, ok (no error), err (message
%   or ''), planOK (planner reports a feasible, verified plan), collision
%   (executed path enters an obstacle interior), leftMap (executed path
%   leaves the bbox), leftSet / h1neg
%   (GCS-CLF-CBF only: certificate violated; false for the PIDs), safe,
%   converged (|[x - qT; xdot]| <= tolArr at the end), success (ok, planOK,
%   safe and converged), arrival (first time after which
%   |[x - qT; xdot]| <= tolArr for good; NaN if not converged) [s],
%   planLength (planned polyline: SPP crossing points, GCS samples or DCP
%   points), length (executed), clearance (min distance of the executed
%   path to the obstacles; -1 inside one), maxU, effort (int |u|^2 dt),
%   tPlan, tTrack [s] (tPlan is shared by the levels planned once).
%   trace: 1 x numel(levels) struct: ref (2 x K planned points: CLF-CBF
%   targets with q0 prepended, GCS samples or DCP points), x (2 x K executed
%   positions), t (1 x K).
%
%   DCP-PID control period: ~0.02 s on the linearly interpolated plan (the
%   tracker otherwise runs at the plan's Ts, up to 0.44 s at level 1, too
%   slow for Kp = 25). Both PID runs get tSettle = 20 s after the plan.

tolArr = 1e-2;  tSettle = 20;  vbar = [0.5 1 2];
blank = struct('tech', tech, 'level', NaN, 'ok', false, 'err', '', 'planOK', false, ...
    'collision', false, 'leftMap', false, 'leftSet', false, 'h1neg', false, 'safe', false, 'converged', false, ...
    'success', false, 'arrival', NaN, 'planLength', NaN, 'length', NaN, 'clearance', NaN, ...
    'maxU', NaN, 'effort', NaN, 'tPlan', NaN, 'tTrack', NaN);
res = repmat(blank, 1, numel(levels));
trace = repmat(struct('ref', [], 'x', [], 't', []), 1, numel(levels));
q0 = M.q0(:);  qT = M.qT(:);
plen = @(Q) sum(vecnorm(diff(Q, 1, 2)));
plan = [];  perr = '';  tPlan = NaN;
try                                     % level-independent plans
    t0 = tic;
    switch tech
        case 'GCS-CLF-CBF'
            regions = sort_regions(free_space_decomposition(M.bbox, M.obstacles, 0.1), q0);
            nbr = adjacent_regions(regions);
            rcs = cellfun(@(v) ConvexSet.polygon(v), regions, 'UniformOutput', false);
            pieces = convex_obstacle_pieces(M.obstacles);
            gph = build_intersection_graph(q0, qT, rcs, nbr);
            [path, pos] = ShortestPathProblem(gph, 's', 't').solve(false);
            [seq, keep] = intersection_path_regions(path, rcs, q0, qT);
            W = pos(:, 2:end-1);  W = W(:, keep);
            chain = build_safe_chain(regions, seq, pieces, struct(), firi_bridge_table(regions, nbr, pieces));
            P0 = clf_params(1);
            [tg, ~, ~, sig] = chain_targets(chain, W, q0, qT, P0);
            plan = struct('chain', chain, 'tg', tg, 'sig', sig, 'len', plen([q0 W qT]));
        case 'DCP-PID'
            T1 = 1.2 * norm(qT - q0);                        % horizon at vbar = 1
            lo = min(M.bbox);  hi = max(M.bbox);              % workspace walls: DCP has no bbox constraint
            walls = {[lo(1)-1 lo(2)-1; hi(1)+1 lo(2)-1; hi(1)+1 lo(2); lo(1)-1 lo(2)], ...
                [lo(1)-1 hi(2); hi(1)+1 hi(2); hi(1)+1 hi(2)+1; lo(1)-1 hi(2)+1], ...
                [lo(1)-1 lo(2); lo(1) lo(2); lo(1) hi(2); lo(1)-1 hi(2)], ...
                [hi(1) lo(2); hi(1)+1 lo(2); hi(1)+1 hi(2); hi(1) hi(2)]};
            plan = dcp_polygon_planner(q0, qT, [M.obstacles(:)', walls], struct('N', 60, 'Ts', T1 / 60, ...
                'vmax', sqrt(2), 'margin', 0.15));
        case 'GCS-PID'
        otherwise
            error('compare_track:tech', 'Unknown technique "%s".', tech);
    end
    tPlan = toc(t0);
catch ME
    perr = ME.message;
end
for k = 1:numel(levels)
    lv = levels(k);  r = blank;  r.level = lv;
    if ~isempty(perr), r.err = perr;  res(k) = r;  continue; end
    try
        switch tech
            case 'GCS-CLF-CBF'
                r.tPlan = tPlan;  r.planOK = true;  r.planLength = plan.len;
                out = double_integrator_safe_chain_clf_cbf(plan.chain.sets, plan.tg, q0, [0; 0], ...
                    clf_params(vbar(lv)), plan.sig);
                r.tTrack = out.wallTime;
                t = out.t(:)';  x = out.x;  z = out.z;  u = out.u;
                r.leftSet = out.verification.minMargin < -1e-9;
                r.h1neg = out.verification.minH1 < -1e-9;
                ref = [q0, plan.tg];
            case 'GCS-PID'
                prm = struct('a', 1, 'b', 0, 'c', 0, 'eps', 1e-1, 'eta', 1, 'd', 3, 'vmax', vbar(lv), ...
                    'hdotMin', 1e-1, 'v0', [0; 0], 'vT', [0; 0], 'Tmax', 100, 'nSample', 1000);
                t0 = tic;
                V = free_space_decomposition(M.bbox, inflate_obstacles(M.obstacles, 0.25));
                rcs = cellfun(@(v) ConvexSet.polygon(v), V, 'UniformOutput', false);
                [~, ~, ~, info] = GcsMotionPlanner(rcs, q0, qT, prm).solve(false);
                r.tPlan = toc(t0);
                r.planOK = info.trajectory.verification.pass;
                s = info.trajectory.sample;
                th = s.t(end) + (0.05:0.05:tSettle)';          % hold the goal at rest
                refH = struct('t', [s.t(:); th], 'q', [s.q; repmat(qT', numel(th), 1)], ...
                    'qdot', [s.qdot; zeros(numel(th), 2)]);
                t0 = tic;
                out = track_gcs_pid(refH, struct('Kp', 25, 'Ki', 5, 'Kd', 10), []);
                r.tTrack = toc(t0);
                t = out.t(:)';  x = out.q';  z = out.qdot';  u = out.u';
                ref = s.q';  r.planLength = plen(ref);
            case 'DCP-PID'
                r.tPlan = tPlan;  r.planOK = plan.feasible;  r.planLength = plan.L;
                T = plan.t(end) / vbar(lv);                     % same points, retimed
                tp = plan.t / vbar(lv);
                tq = linspace(0, T, ceil(T / 0.02) + 1);        % ~50 Hz control
                fine = struct('t', tq, 'x', interp1(tp, plan.x', tq)', ...
                    'v', [interp1(tp(1:end-1), plan.v(:, 1:end-1)' * vbar(lv), tq(1:end-1), ...
                    'previous', 'extrap')', [0; 0]]);
                t0 = tic;
                out = pid_trajectory_tracker(fine, struct('m', 1, 'c', 0, 'tSettle', tSettle));
                r.tTrack = toc(t0);
                t = out.t;  x = out.p;  z = out.v;  u = [out.u, out.u(:, end)];
                ref = plan.x;
        end
    catch ME
        r.err = ME.message;  res(k) = r;  continue
    end
    r.ok = true;
    e = vecnorm([x - qT; z]);
    r.converged = e(end) <= tolArr || (strcmp(tech, 'GCS-CLF-CBF') && out.verification.converged);
    last = find(e > tolArr, 1, 'last');
    if r.converged, r.arrival = t(min([last + 1, numel(t)])); end
    r.clearance = path_clearance(x, M.obstacles);
    r.collision = r.clearance < 0;
    lo = min(M.bbox)';  hi = max(M.bbox)';
    r.leftMap = any(x < lo - 1e-9 | x > hi + 1e-9, 'all');
    r.safe = ~(r.collision || r.leftMap || r.leftSet || r.h1neg);
    r.success = r.planOK && r.safe && r.converged;
    r.length = plen(x);
    r.maxU = max(vecnorm(u));
    r.effort = trapz(t, sum(u.^2, 1));
    res(k) = r;
    trace(k) = struct('ref', ref, 'x', x, 't', t);
end
end

function P = clf_params(g)
P = safe_chain_params(struct('kappa', 80, 'gamma_bar', g, 'alpha_bar', 3 * g, ...
    'mu', 0.2, 'sigma', 0.2 / 3, 't_max', 200, 'wall_max', 120));
end

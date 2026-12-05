%% COMPARE_TURN_PENALTY  Main GCS + CLF-CBF pipeline vs its turn-penalty version.
% Same decomposition, FIRI table, chain lookup, targets and tracker; only
% the SPP differs:
%   MAIN  ShortestPathProblem: min sum |x_{i+1} - x_i|
%   TURN  turn_penalty/ShortestPathProblemTurn: min sum |x_{i+1} - x_i| +
%         lambda sum |d_i - d_{i-1}|, d_i = x_{i+1} - x_i (vectors of two
%         consecutive edges: head of one = tail of the other), convex (SOC)
% Map: three staggered 0.4-wide walls between start and goal. The shortest
% route slaloms around the three wall tips (6 tight turns); the route over
% the middle wall is 4.6% longer with fewer, milder turns. A double integrator
% tracking the slalom brakes and turns at every tip; the CLF-CBF tracker only
% sees the next target, so planning the turns away is the only lever.
% Runs:
%   MAIN, TURN        same gains (gcs_clf_cbf benchmark nominal level:
%                     gamma_bar 1, alpha_bar 3, mu 0.2, kappa 80)
%   TURN, same time   gamma_bar (alpha_bar = 3 gamma_bar) rescaled until TURN
%                     arrives with MAIN (secant, 2% tolerance): effort at
%                     equal convergence time (a faster run costs more effort,
%                     so same-gain effort alone mixes speed and route)
% Metrics: arrival = convergence time (|[x - qT; z]| <= tol_final), effort
% int |u|^2 dt, int |u| dt, peak |u|, planned / executed length, planned
% turn sum |d_i - d_{i-1}|, clearance to the true obstacles (-1 = inside),
% min h1, jumps; times: decomposition (offline, shared), SPP, chain lookup +
% targets, tracking wall-clock; SPP relaxation gap. Planning-only lambda
% sweep (route, length, turn, gap) for the relative weight.
% Plot: planned points (light dots, dashed) and executed paths (solid);
% |u| and speed |z| over time.
% Requires: YALMIP + a conic solver, Optimization Toolbox.

clear; clc;

rect = @(x1, x2, y1, y2) [x1 y1; x2 y1; x2 y2; x1 y2];
bbox = [0 0; 10 0; 10 10; 0 10];
obstacles = {rect(2.6, 3.0, 0, 5.8), rect(4.8, 5.2, 4.2, 8.0), rect(7.0, 7.4, 0, 5.8)};
q0 = [0.8; 5];  qT = [9.2; 5];
lambda = 0.5;                                    % turn weight (length weight 1)
lambdaSweep = [0 0.05 0.1 0.25 0.5 1 2];         % planning-only sweep (0 = main costs)
minEdge = 0.1;
gNom = 1;
P = gains(gNom);

%% Decomposition (offline, shared)
t0 = tic;
regions = sort_regions(free_space_decomposition(bbox, obstacles, minEdge), q0);
nbr = adjacent_regions(regions);
rcs = cellfun(@(v) ConvexSet.polygon(v), regions, 'UniformOutput', false);
pieces = convex_obstacle_pieces(obstacles);
firiTable = firi_bridge_table(regions, nbr, pieces);
tDecomp = toc(t0);
ShortestPathProblem(build_intersection_graph(q0, qT, rcs, nbr), 's', 't').solve(false);  % warm-up: YALMIP first-call overhead

%% Planning (online): MAIN and TURN
pl = [plan(0, q0, qT, regions, rcs, nbr, pieces, firiTable, P), ...
      plan(lambda, q0, qT, regions, rcs, nbr, pieces, firiTable, P)];

%% Tracking (online)
names = {'MAIN', sprintf('TURN (lambda %.2g)', lambda), 'TURN, same time'};
r = [track(pl(1), q0, qT, P, obstacles, gNom), track(pl(2), q0, qT, P, obstacles, gNom)];
% Same convergence time: arrival ~ 1/gamma_bar; secant on log(arrival) vs log(gamma_bar).
g = [gNom, gNom * r(2).arrival / r(1).arrival];  a = [r(2).arrival, NaN];
for it = 1:4
    rs = track(pl(2), q0, qT, gains(g(end)), obstacles, g(end));
    a(end) = rs.arrival;
    if abs(rs.arrival / r(1).arrival - 1) <= 0.02 || ~rs.converged, break; end
    s = diff(log(a(end-1:end))) / diff(log(g(end-1:end)));
    g(end+1) = g(end) * (r(1).arrival / rs.arrival)^(1 / s); %#ok<SAGROW>
    a(end+1) = NaN; %#ok<SAGROW>
end
r(3) = rs;
if abs(rs.arrival / r(1).arrival - 1) > 0.02
    warning('compare_turn_penalty:sametime', ...
        'TURN arrival %.2f s not within 2%% of MAIN %.2f s after %d runs.', rs.arrival, r(1).arrival, it);
end

%% Report
fprintf('Decomposition (offline, shared): %d regions, %d FIRI sets, %.2f s\n', ...
    numel(regions), firiTable.nSets, tDecomp);
fprintf('\nPlanning-only lambda sweep (route, planned length / turn, relaxation gap, SPP time)\n');
fprintf('%7s  %-24s %8s %8s %8s %7s\n', 'lambda', 'regions', 'length', 'turn', 'gap', 'tSPP');
for lam = lambdaSweep
    t0 = tic;
    gph = build_intersection_graph(q0, qT, rcs, nbr);
    [pth, pos, ~, inf1] = ShortestPathProblemTurn(gph, 's', 't', lam).solve(false);
    tS = toc(t0);
    [sq, kp] = intersection_path_regions(pth, rcs, q0, qT);
    W = pos(:, 2:end-1);
    [L, T] = ShortestPathProblemTurn.cost_terms([q0, W(:, kp), qT]);
    fprintf('%7.2f  %-24s %8.3f %8.3f %8.3f %7.2f\n', lam, mat2str(sq), L, T, inf1.optimality_gap, tS);
end
fprintf('\n');
rows = {'gamma_bar', 'gamma';  'arrival [s]', 'arrival';  'effort int|u|^2', 'effort';  ...
        'int|u| dt', 'effort1';  'peak |u|', 'maxU';  'executed length', 'length';  ...
        'clearance', 'clearance';  'min h1', 'minH1';  'jumps', 'nJumps';  'converged', 'converged';  ...
        'tracking wall [s]', 'tTrack'};
fprintf('%-20s %10s %10s %10s\n', 'planning', 'MAIN', 'TURN', '');
prow = {'regions', @(p) numel(p.seq);  'planned length', @(p) p.len;  'planned turn', @(p) p.turn;  ...
        'safe sets', @(p) numel(p.chain.sets);  'relaxation gap', @(p) p.gap;  'SPP [s]', @(p) p.tSpp;  ...
        'chain+targets [s]', @(p) p.tChain;  'planning [s]', @(p) p.tPlan};
for k = 1:size(prow, 1)
    fprintf('%-20s %10.4g %10.4g\n', prow{k, 1}, prow{k, 2}(pl(1)), prow{k, 2}(pl(2)));
end
fprintf('region sequence      MAIN %s | TURN %s\n', mat2str(pl(1).seq), mat2str(pl(2).seq));
fprintf('\n%-20s %10s %10s %10s\n', 'tracking', 'MAIN', 'TURN', 'TURN st');
for k = 1:size(rows, 1)
    fprintf('%-20s %10.4g %10.4g %10.4g\n', rows{k, 1}, r(1).(rows{k, 2}), r(2).(rows{k, 2}), r(3).(rows{k, 2}));
end
fprintf('TURN vs MAIN, same gains: arrival %+.1f%%, effort %+.1f%%, peak |u| %+.1f%%\n', ...
    pct(r(2).arrival, r(1).arrival), pct(r(2).effort, r(1).effort), pct(r(2).maxU, r(1).maxU));
fprintf('TURN vs MAIN, same time (%.2f vs %.2f s): effort %+.1f%%, int|u| %+.1f%%, peak |u| %+.1f%%\n', ...
    r(3).arrival, r(1).arrival, pct(r(3).effort, r(1).effort), pct(r(3).effort1, r(1).effort1), ...
    pct(r(3).maxU, r(1).maxU));
for k = 1:3
    if r(k).clearance < 0
        warning('compare_turn_penalty:collision', '%s: executed path enters a true obstacle.', names{k});
    end
    if ~r(k).converged
        warning('compare_turn_penalty:noconv', '%s: did not converge to the goal.', names{k});
    end
end

%% Plot
col = [0.85 0.10 0.55; 0.00 0.55 0.90];          % MAIN magenta, TURN blue (as report_comparison)
figure('Color', 'w', 'Position', [60 80 1500 520]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl, 1);  hold(ax, 'on');  axis(ax, 'equal');  box(ax, 'on');
for k = 1:numel(obstacles)
    fill(ax, obstacles{k}(:, 1), obstacles{k}(:, 2), [0.72 0.72 0.75], 'EdgeColor', 'none');
end
h = gobjects(1, 2);
for k = 1:2
    ref = [q0, pl(k).targets];
    plot(ax, ref(1, :), ref(2, :), '--', 'Color', 0.45 * col(k, :) + 0.55, 'LineWidth', 1, 'Marker', '.', 'MarkerSize', 12);
    h(k) = plot(ax, r(k).x(1, :), r(k).x(2, :), '-', 'Color', col(k, :), 'LineWidth', 1.8);
end
plot(ax, q0(1), q0(2), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
plot(ax, qT(1), qT(2), 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 6);
xlim(ax, [0 10]);  ylim(ax, [0 10]);  xlabel(ax, 'x');  ylabel(ax, 'y');
legend(ax, h, {sprintf('MAIN: plan %.2f, arrival %.1f s', pl(1).len, r(1).arrival), ...
    sprintf('TURN: plan %.2f, arrival %.1f s', pl(2).len, r(2).arrival)}, 'Location', 'southoutside', 'Box', 'off');
title(ax, 'Planning (dashed dots: targets) and tracking (solid)');
sty = {'-', '-', ':'};  cc = [col; col(2, :)];
for p = 1:2
    ax = nexttile(tl, p + 1);  hold(ax, 'on');  grid(ax, 'on');  box(ax, 'on');
    for k = 1:3
        if p == 1, y = vecnorm(r(k).u); else, y = vecnorm(r(k).z); end
        plot(ax, r(k).t, y, sty{k}, 'Color', cc(k, :), 'LineWidth', 1.4);
    end
    xlabel(ax, 't [s]');
    if p == 1
        ylabel(ax, '|u|');  title(ax, 'Control input');
        legend(ax, {sprintf('MAIN: int|u|^2 %.1f', r(1).effort), sprintf('TURN: int|u|^2 %.1f', r(2).effort), ...
            sprintf('TURN same time: int|u|^2 %.1f', r(3).effort)}, 'Location', 'northeast');
    else
        ylabel(ax, '|z|');  title(ax, 'Speed');
    end
end
title(tl, sprintf('MAIN vs TURN (lambda = %.2g): same gains, and TURN retimed to the MAIN arrival (dotted)', lambda));

% =========================================================================
function P = gains(g)
P = safe_chain_params(struct('kappa', 80, 'gamma_bar', g, 'alpha_bar', 3 * g, ...
    'mu', 0.2, 'sigma', 0.2 / 3, 't_max', 200, 'wall_max', 120));
end

function p = plan(lam, q0, qT, regions, rcs, nbr, pieces, firiTable, P)
% SPP (main if lam = 0, else turn penalty), chain lookup, targets.
t0 = tic;
gph = build_intersection_graph(q0, qT, rcs, nbr);
if lam == 0
    [path, pos, ~, info] = ShortestPathProblem(gph, 's', 't').solve(false);
else
    [path, pos, ~, info] = ShortestPathProblemTurn(gph, 's', 't', lam).solve(false);
end
[seq, keep] = intersection_path_regions(path, rcs, q0, qT);
W = pos(:, 2:end-1);  W = W(:, keep);
tSpp = toc(t0);
t1 = tic;
chain = build_safe_chain(regions, seq, pieces, struct(), firiTable);
[targets, ~, ~, sig] = chain_targets(chain, W, q0, qT, P);
[len, turn] = ShortestPathProblemTurn.cost_terms([q0, W, qT]);
p = struct('seq', seq, 'W', W, 'chain', chain, 'targets', targets, 'sig', sig, 'len', len, ...
    'turn', turn, 'gap', info.optimality_gap, 'tSpp', tSpp, 'tChain', toc(t1), 'tPlan', toc(t0));
end

function r = track(p, q0, qT, P, obstacles, g)
out = double_integrator_safe_chain_clf_cbf(p.chain.sets, p.targets, q0, [0; 0], P, p.sig);
v = out.verification;
un = vecnorm(out.u);
r = struct('gamma', g, 'arrival', out.t(end), 'converged', v.converged, ...
    'effort', trapz(out.t, un.^2), 'effort1', trapz(out.t, un), 'maxU', max(un), ...
    'length', sum(vecnorm(diff(out.x, 1, 2))), 'clearance', path_clearance(out.x, obstacles), ...
    'minH1', v.minH1, 'nJumps', v.nJumps, 'tTrack', out.wallTime, 't', out.t(:)', 'x', out.x, ...
    'z', out.z, 'u', out.u);
if v.converged, assert(norm([out.x(:, end) - qT; out.z(:, end)]) <= 1e-2, 'compare_turn_penalty:goal', ...
        'Converged flag set away from the goal.'); end
end

function d = pct(a, b)
d = 100 * (a / b - 1);
end

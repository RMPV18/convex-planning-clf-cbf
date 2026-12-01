%% DEMO_FAILURES  Replay a Monte Carlo failure case saved by run_benchmark.
% Cases live in failures/<technique>/case_<seed>_<model>.mat (technique
% folders: main, main_od, online_firi, gcs_bezier). Set
% `tech` and `k` (k-th case of that folder; the list is printed). The map is
% re-planned (benchmark_plan, same seed => same plan) and the technique is
% re-run with the saved gains and model; the figure shows the sequence of
% safe sets, the executed path, the jumps and the stored failure reason.
% Requires: YALMIP + a conic solver, Optimization Toolbox.

clear; clc;
tech = 'online_firi';   % main | main_od | online_firi | gcs_bezier
k = 1;

here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));                       % benchmark_* functions
cases = dir(fullfile(here, tech, 'case_*.mat'));
if isempty(cases)
    fprintf('No failure cases of %s.\n', tech);  return
end
fprintf('%d cases of %s:\n', numel(cases), tech);
for c = 1:numel(cases), fprintf('  %2d  %s\n', c, cases(c).name); end
load(fullfile(cases(k).folder, cases(k).name), 'M', 'caseInfo');
c = caseInfo;
Pl = benchmark_plan(M, c.gcsParams);
[res, out, tg] = benchmark_track(Pl, M, c.tech, c.model, c.params, c.onlineOpts);
fprintf('Map %d (%s, %d obstacles), %s, %s\n', M.seed, M.cfg, M.nPlaced, c.tech, c.model);
fprintf('Stored: success %d, converged %d, collision %d, left set %d, h1<0 %d, stage "%s", error "%s"\n', ...
    c.res.success, c.res.converged, c.res.collision, c.res.leftSet, c.res.h1neg, c.res.stage, c.res.err);
fprintf('Replay: success %d, converged %d, collision %d, left set %d, h1<0 %d, stage "%s", error "%s"\n', ...
    res.success, res.converged, res.collision, res.leftSet, res.h1neg, res.stage, res.err);

figure('Color', 'w');
if isempty(out)                                 % failed before tracking: show the map and plan
    plot_safe_chain(M.obstacles, {}, struct('crossings', Pl.pos, 'q0', M.q0, 'qT', M.qT, ...
        'others', {Pl.regions}, 'box', [0 10 0 10]));
else
    switch c.tech
        case 'ONLINE', setsV = out.setsV;  ref = Pl.pos;
        case 'GCS', setsV = cellfun(@(S) polytope_vertices_2d(S.A, S.b), Pl.chainG.sets, 'UniformOutput', false);  ref = Pl.qG';
        otherwise, setsV = cellfun(@(S) polytope_vertices_2d(S.A, S.b), Pl.chain.sets, 'UniformOutput', false);  ref = Pl.pos;
    end
    plot_safe_chain(M.obstacles, setsV, struct('x', out.x, 'jumps', out.jumps, 't', out.t, ...
        'targets', tg, 'crossings', ref, 'q0', M.q0, 'qT', M.qT, 'box', [0 10 0 10]));
end
title({sprintf('%s / %s, map %d', c.tech, strrep(c.model, '_', ' '), M.seed), ...
    strrep(c.res.err, '_', ' ')}, 'FontSize', 9);

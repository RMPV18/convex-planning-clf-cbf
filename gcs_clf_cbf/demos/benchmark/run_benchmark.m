%% RUN_BENCHMARK  Monte Carlo battery: main gcs_clf_cbf vs its secondary versions.
% Techniques (benchmark_track): MAIN, MAIN-OD (optimal-decay CBF, folder
% optimal_decay/), ONLINE (online FIRI), GCS (Bezier).
% Models: double integrator, in-plane Clohessy-Wiltshire satellite,
% quadratic-drag vehicle (all second order, fully actuated; no disturbances).
% Maps (benchmark_map): 'scattered' convex polygons, 'nonconvex' L-shapes,
% 'clutter' narrow passages, with N = 4, 8, 12 obstacles, nRep maps each.
%
% 1. TUNING (fairness): every technique gets its own gains, chosen on
%    separate tuning maps (double integrator) from a grid over gamma_bar,
%    alpha_bar/gamma_bar, mu (sigma = mu/3) and, for MAIN-OD, od_p. A run
%    counts as a success if it is safe, converges and keeps max|u| <= uMax
%    (same actuator budget for all, otherwise faster = larger gains).
%    Best = most successes, then the shortest mean arrival time.
% 2. MONTE CARLO: every map is planned once (benchmark_plan) and tracked by
%    every technique and model. One file per map in results/ (re-running
%    skips finished maps: delete results/ to start over).
% 3. FAILURES (unsafe, not converged, or error) are saved as cases in
%    failures/<technique>/case_<seed>_<model>.mat; replay one with
%    failures/demo_failures.m. Statistics: report_benchmark.
% Requires: YALMIP + a conic solver, Optimization Toolbox, Statistics Toolbox.

clear; clc;
here = fileparts(mfilename('fullpath'));
resDir = fullfile(here, 'results');  failDir = fullfile(here, 'failures');
if ~exist(resDir, 'dir'), mkdir(resDir); end
techs = {'MAIN', 'MAIN-OD', 'ONLINE', 'GCS'};
techDir = containers.Map(techs, {'main', 'main_od', 'online_firi', 'gcs_bezier'});
models = {'double_integrator', 'satellite_cw', 'drag'};
cfgs = {'scattered', 'nonconvex', 'clutter'};  Ns = [4 8 12];  nRep = 12;
uMax = 10;
base = struct('kappa', 80, 't_max', 200, 'wall_max', 120);   % per-run wall-clock budget [s]
gcsParams = struct('a', 1, 'b', 0, 'c', 0, 'eps', 1e-1, 'eta', 1, 'd', 3, 'vmax', 1, ...
    'hdotMin', 1e-1, 'v0', [0; 0], 'vT', [0; 0], 'Tmax', 100, 'nSample', 200);
onlineOpts = struct('delta', 0.1, 'boxPad', 2.0, 'dtCheck', 0.05);

%% 1. Tuning
tunedFile = fullfile(resDir, 'tuned_params.mat');
if exist(tunedFile, 'file')
    load(tunedFile, 'tuned', 'tuneLog');
else
    tuneMaps = cell(1, 6);  tunePlans = cell(1, 6);
    for k = 1:6
        tuneMaps{k} = benchmark_map(cfgs{mod(k-1, 3) + 1}, 8, 9000 + k);
        tunePlans{k} = benchmark_plan(tuneMaps{k}, gcsParams);
    end
    grid = {};
    for g = [0.5 1 2]
        for ar = [1.5 3]
            for mu = [0.1 0.2]
                c = base;  c.gamma_bar = g;  c.alpha_bar = ar * g;  c.mu = mu;  c.sigma = mu / 3;
                grid{end+1} = c; %#ok<SAGROW>
            end
        end
    end
    tuned = struct();  tuneLog = struct();
    for tc = {'MAIN', 'MAIN-OD', 'ONLINE', 'GCS'}
        cand = grid;
        if strcmp(tc{1}, 'MAIN-OD')
            cand = {};
            for p = [0.2 1]
                for c = 1:numel(grid), g = grid{c};  g.od_p = p;  cand{end+1} = g; end %#ok<SAGROW>
            end
        end
        score = zeros(numel(cand), 2);
        for c = 1:numel(cand)
            ns = 0;  arr = [];
            for k = 1:6
                r = benchmark_track(tunePlans{k}, tuneMaps{k}, tc{1}, 'double_integrator', cand{c}, onlineOpts);
                if r.success && r.maxU <= uMax, ns = ns + 1;  arr(end+1) = r.arrival; end %#ok<SAGROW>
            end
            if ns == 0, score(c, :) = [0 inf]; else, score(c, :) = [ns mean(arr)]; end
            fprintf('tune %-7s %2d/%d: gamma %.1f alpha %.1f mu %.2f -> success %d/6, mean arrival %.1f\n', ...
                tc{1}, c, numel(cand), cand{c}.gamma_bar, cand{c}.alpha_bar, cand{c}.mu, score(c, 1), score(c, 2));
        end
        [~, best] = sortrows([-score(:, 1), score(:, 2)]);
        key = strrep(tc{1}, '-', '_');
        tuned.(key) = cand{best(1)};  tuneLog.(key) = struct('cand', {cand}, 'score', score);
    end
    save(tunedFile, 'tuned', 'tuneLog', 'uMax');
end
disp(tuned);

%% 2. Monte Carlo
for ci = 1:numel(cfgs)
    for ni = 1:numel(Ns)
        for rep = 1:nRep
            seed = 10000 * ci + 100 * Ns(ni) + rep;
            f = fullfile(resDir, sprintf('map_%d.mat', seed));
            if exist(f, 'file'), continue; end
            M = benchmark_map(cfgs{ci}, Ns(ni), seed);
            Pl = benchmark_plan(M, gcsParams);
            R = [];
            for tc = techs
                prm = tuned.(strrep(tc{1}, '-', '_'));  prm.wall_max = base.wall_max;
                for md = models
                    r = benchmark_track(Pl, M, tc{1}, md{1}, prm, onlineOpts);
                    r.cfg = M.cfg;  r.N = M.nPlaced;  r.seed = seed;  r.tDecomp = Pl.time.decomp;
                    R = [R, r]; %#ok<AGROW>
                    if ~r.success
                        d = fullfile(failDir, techDir(tc{1}));
                        if ~exist(d, 'dir'), mkdir(d); end
                        caseInfo = struct('tech', tc{1}, 'model', md{1}, 'params', prm, ...
                            'onlineOpts', onlineOpts, 'gcsParams', gcsParams, 'res', r);
                        save(fullfile(d, sprintf('case_%d_%s.mat', seed, md{1})), 'M', 'caseInfo');
                    end
                end
            end
            save(f, 'M', 'R');
            fprintf('map %d (%s, N=%d): success %d/%d\n', seed, M.cfg, M.nPlaced, sum([R.success]), numel(R));
        end
    end
end
fprintf('Monte Carlo finished; run report_benchmark for the statistics.\n');

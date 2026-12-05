%% RUN_COMPARISON  Battery GCS-CLF-CBF (main) vs GCS-PID vs DCP-PID, double integrator.
% Every technique keeps the gains and margins of its own demo; the only
% knob is a speed level (compare_track): 1 slow, 2 nominal, 3 fast. The
% CLF-CBF level 2 is the tuned setting of the gcs_clf_cbf benchmark.
% 1. SCENARIOS (comparison_scenarios): hand-made maps, one weakness each.
% 2. MONTE CARLO: random maps of the gcs_clf_cbf benchmark (benchmark_map,
%    same seeds) for 'scattered', 'nonconvex', 'clutter' x N = 4, 8 x nRep.
% Every map x technique x level run is saved in results/<name>.mat
% (R: res structs, T: traces, M: map); a rerun skips finished maps, so the
% battery can be stopped and resumed. Statistics and figures:
% report_comparison.
% Load: run single-threaded and at low priority, e.g.
%   matlab -batch "startup; run_comparison" -singleCompThread
% DCP-PID planning dominates the time (CVX, 2m+2 homotopy starts).
% Requires: YALMIP + MOSEK, CVX, Optimization Toolbox.

here = fileparts(mfilename('fullpath'));
resDir = fullfile(here, 'results');
if ~exist(resDir, 'dir'), mkdir(resDir); end
techs = {'GCS-CLF-CBF', 'GCS-PID', 'DCP-PID'};
levels = 1:3;
cfgs = {'scattered', 'nonconvex', 'clutter'};  Ns = [4 8];  nRep = 3;

jobs = comparison_scenarios();
for ci = 1:numel(cfgs)
    for ni = 1:numel(Ns)
        for rep = 1:nRep
            jobs{end+1} = 10000 * ci + 100 * Ns(ni) + rep; %#ok<SAGROW> % benchmark seed
        end
    end
end
compare_track(jobs{1}, 'GCS-CLF-CBF', []);  % warm-up: YALMIP's first call is slow
for j = 1:numel(jobs)
    if isnumeric(jobs{j})
        name = sprintf('map_%d', jobs{j});
    else
        name = ['scenario_' jobs{j}.cfg];
    end
    f = fullfile(resDir, [name '.mat']);
    if exist(f, 'file'), continue; end
    if isnumeric(jobs{j})
        sd = jobs{j};
        M = benchmark_map(cfgs{floor(sd / 10000)}, mod(floor(sd / 100), 100), sd);
    else
        M = jobs{j};
    end
    R = [];  T = [];
    for tc = techs
        [r, tr] = compare_track(M, tc{1}, levels);
        R = [R, r];  T = [T, tr]; %#ok<AGROW>
    end
    save(f, 'M', 'R', 'T');
    fprintf('%s: success %d/%d | %s\n', name, sum([R.success]), numel(R), ...
        strjoin(arrayfun(@(r) sprintf('%s L%d %s', r.tech, r.level, verdict(r)), R, 'UniformOutput', false), ', '));
end
fprintf('Battery finished; run report_comparison for the statistics.\n');

function s = verdict(r)
if ~r.ok, s = 'error';
elseif ~r.safe, s = 'UNSAFE';
elseif ~r.planOK, s = 'plan-infeasible';
elseif ~r.converged, s = 'not-converged';
else, s = 'ok';
end
end

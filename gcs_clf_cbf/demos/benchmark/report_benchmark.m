%% REPORT_BENCHMARK  Statistics of the Monte Carlo battery (run_benchmark).
% Reads results/map_*.mat and results/tuned_params.mat; prints per technique
% and model (and per map configuration):
%   success  = safe and converged;  unsafe = collision with an obstacle, left
%   the active safe set or h1 < 0;  timeout = safe but not converged by t_max;
%   error = pipeline error (planning, targets or tracker);  u>uMax = runs
%   whose peak input exceeds the tuning budget;
%   arrival, length, peak |u|, effort int|u|^2 dt: median [10th-90th
%   percentile] over the successful runs;  tPlan, tTrack: median wall-clock.
% Writes results/summary.txt and results/summary_<stat>.png figures.

clear; clc;
here = fileparts(mfilename('fullpath'));
resDir = fullfile(here, 'results');
files = dir(fullfile(resDir, 'map_*.mat'));
assert(~isempty(files), 'report_benchmark:empty', 'No results in %s: run run_benchmark first.', resDir);
load(fullfile(resDir, 'tuned_params.mat'), 'tuned', 'uMax');
R = [];
for k = 1:numel(files)
    S = load(fullfile(resDir, files(k).name), 'R');
    R = [R, S.R]; %#ok<AGROW>
end
techs = {'MAIN', 'MAIN-OD', 'ONLINE', 'GCS'};
models = {'double_integrator', 'satellite_cw', 'drag'};
cfgs = {'scattered', 'nonconvex', 'clutter'};
fid = fopen(fullfile(resDir, 'summary.txt'), 'w');
cleaner = onCleanup(@() fclose(fid));
out = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];
out('Monte Carlo: %d maps, %d runs. uMax = %g. Tuned gains:\n', numel(files), numel(R), uMax);
for tc = techs
    p = tuned.(strrep(tc{1}, '-', '_'));
    out('  %-8s gamma_bar %.2f alpha_bar %.2f mu %.2f sigma %.3f%s\n', tc{1}, p.gamma_bar, ...
        p.alpha_bar, p.mu, p.sigma, odstr(p));
end
pct = @(x) sprintf('%5.1f', 100 * mean(x));
q = @(x) sprintf('%7.2f [%6.2f-%6.2f]', median(x), prctile(x, 10), prctile(x, 90));
hdr = sprintf('%-8s %-17s %4s | %7s %6s %7s %6s %6s | %-24s %-24s %-24s %-24s | %7s %7s\n', ...
    'tech', 'model', 'runs', 'succ%', 'unsafe', 'timeout', 'error', 'u>uMax', ...
    'arrival [s]', 'length', 'peak |u|', 'effort', 'tPlan', 'tTrack');
for scope = [{'all'}, cfgs]
    out('\n=== maps: %s ===\n%s', scope{1}, hdr);
    for tc = techs
        for md = models
            sel = strcmp({R.tech}, tc{1}) & strcmp({R.model}, md{1});
            if ~strcmp(scope{1}, 'all'), sel = sel & strcmp({R.cfg}, scope{1}); end
            r = R(sel);  ok = [r.success];  s = r(ok);
            if isempty(r), continue; end
            unsafe = [r.ok] & ~[r.safe];  tout = [r.ok] & [r.safe] & ~[r.converged];
            stat = '%-24s %-24s %-24s %-24s';
            if isempty(s)
                st = sprintf(stat, '-', '-', '-', '-');
            else
                st = sprintf(stat, q([s.arrival]), q([s.length]), q([s.maxU]), q([s.effort]));
            end
            out('%-8s %-17s %4d | %7s %6d %7d %6d %6d | %s | %7.2f %7.2f\n', tc{1}, md{1}, numel(r), ...
                pct(ok), sum(unsafe), sum(tout), sum(~[r.ok]), sum([r.ok] & [r.maxU] > uMax), st, ...
                median([r.tPlan], 'omitnan'), median([r.tTrack], 'omitnan'));
        end
    end
end
% Failures by stage / reason
out('\n=== failures (run, stage, reason) ===\n');
for r = R(~[R.success])
    why = r.err;
    if r.ok
        reasons = {'collision', 'left active set', 'h1 < 0', 'not converged'};
        why = strjoin(reasons([r.collision r.leftSet r.h1neg r.safe && ~r.converged]), ', ');
    end
    out('%-8s %-17s map %d (%s, N=%d) stage %-7s : %s\n', r.tech, r.model, r.seed, r.cfg, r.N, ...
        r.stage, why);
end

%% Figures: arrival and peak input distributions, success rate
st = {'arrival', 'maxU', 'effort'};
for k = 1:numel(st)
    figure('Color', 'w', 'Position', [80 80 1200 420]);
    for m = 1:numel(models)
        subplot(1, numel(models), m);
        v = [];  g = {};
        for tc = techs
            r = R(strcmp({R.tech}, tc{1}) & strcmp({R.model}, models{m}) & [R.success]);
            v = [v, [r.(st{k})]]; %#ok<AGROW>
            g = [g, repmat(tc, 1, numel(r))]; %#ok<AGROW>
        end
        if ~isempty(v), boxplot(v, g, 'GroupOrder', techs); end
        title(strrep(models{m}, '_', ' '));  ylabel(st{k});  grid on;
    end
    exportgraphics(gcf, fullfile(resDir, sprintf('summary_%s.png', st{k})), 'Resolution', 110);
end
figure('Color', 'w');
S = zeros(numel(techs), numel(models));
for t = 1:numel(techs)
    for m = 1:numel(models)
        S(t, m) = 100 * mean([R(strcmp({R.tech}, techs{t}) & strcmp({R.model}, models{m})).success]);
    end
end
bar(categorical(techs, techs), S);  ylabel('success [%]');  ylim([0 105]);
legend(strrep(models, '_', ' '), 'Location', 'southoutside', 'Orientation', 'horizontal');
grid on;  title('Safe and converged runs');
exportgraphics(gcf, fullfile(resDir, 'summary_success.png'), 'Resolution', 110);

function s = odstr(p)
if isfield(p, 'od_p'), s = sprintf(' od_p %.2f', p.od_p); else, s = ''; end
end

%% REPORT_COMPARISON  Statistics and figures of the battery (run_comparison).
% Reads results/*.mat and writes:
%   results/summary.txt        tables printed below
%   results/scenario_<name>.png one figure per scenario, panels = levels
%   results/failures/map_<seed>.png  Monte Carlo maps where a run failed
%   results/summary_mc.png     success / unsafe rate, arrival, peak |u|,
%                              clearance per technique and level
% Verdicts: success = plan feasible, safe and converged; unsafe = executed
% path enters an obstacle or leaves the map (or, GCS-CLF-CBF only, its
% certificate is violated); plan-infeasible = planner reports no verified
% plan (the run is still tracked); not converged; error = pipeline error.
% Medians [10th-90th percentile] over the successful runs; tPlan, tTrack:
% medians over the runs.
% Figures: tracked paths solid; planned points (CLF-CBF targets, DCP points,
% GCS samples decimated) as lighter dots joined by dashed lines; no
% technique-specific geometry (safe sets, jumps).

here = fileparts(mfilename('fullpath'));
resDir = fullfile(here, 'results');  failDir = fullfile(resDir, 'failures');
files = dir(fullfile(resDir, '*.mat'));
assert(~isempty(files), 'report_comparison:empty', 'No results in %s: run run_comparison first.', resDir);
if ~exist(failDir, 'dir'), mkdir(failDir); end
techs = {'GCS-CLF-CBF', 'GCS-PID', 'DCP-PID'};
col = [0.85 0.10 0.55; 0.00 0.55 0.90; 1.00 0.55 0.00];   % spring magenta, jet blue, orange
lvlName = {'slow', 'nominal', 'fast'};
fid = fopen(fullfile(resDir, 'summary.txt'), 'w');
cleaner = onCleanup(@() fclose(fid));
out = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];
q = @(x) sprintf('%6.2f [%6.2f-%6.2f]', median(x), prctile(x, 10), prctile(x, 90));

RM = [];  nMaps = 0;
for k = 1:numel(files)
    S = load(fullfile(resDir, files(k).name), 'M', 'R', 'T');
    isScen = startsWith(files(k).name, 'scenario_');
    for i = 1:numel(S.R), S.R(i).cfg = S.M.cfg; end
    if ~isScen, RM = [RM, S.R]; nMaps = nMaps + 1; end %#ok<AGROW>
    bad = ~[S.R.success];
    if isScen || any(bad)
        f = figure('Visible', 'off', 'Position', [0 0 1500 520], 'Color', 'w');
        tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
        for lv = 1:3, plot_map(nexttile(tl), S.M, S.R, S.T, lv, techs, col, lvlName); end
        if isScen
            title(tl, sprintf('%s: %s', S.M.cfg, S.M.note), 'Interpreter', 'none');
            save_png(f, fullfile(resDir, sprintf('scenario_%s.png', S.M.cfg)));
        else
            title(tl, sprintf('map %d (%s, N = %d)', S.M.seed, S.M.cfg, S.M.nPlaced));
            save_png(f, fullfile(failDir, sprintf('map_%d.png', S.M.seed)));
        end
        close(f);
    end
    if isScen
        out('\n=== scenario %s (%s) ===\n', S.M.cfg, S.M.note);
        out('%-12s %-8s %-16s %8s %8s %8s %8s %7s %7s %7s\n', 'tech', 'level', 'verdict', ...
            'arrival', 'planLen', 'length', 'clear.', 'peak|u|', 'tPlan', 'tTrack');
        for r = S.R
            out('%-12s %-8s %-16s %8.2f %8.2f %8.2f %8.3f %7.2f %7.1f %7.1f\n', r.tech, lvlName{r.level}, ...
                verdict(r), r.arrival, r.planLength, r.length, r.clearance, r.maxU, r.tPlan, r.tTrack);
        end
    end
end

if ~isempty(RM)
    hdr = sprintf('%-12s %-8s %4s | %6s %6s %6s %6s %6s | %-24s %-24s %-24s %-24s %-24s | %7s %7s\n', ...
        'tech', 'level', 'runs', 'succ%', 'unsafe', 'infeas', 'noconv', 'error', 'arrival [s]', ...
        'plan length', 'clearance', 'peak |u|', 'effort', 'tPlan', 'tTrack');
    for scope = {'all', 'scattered', 'nonconvex', 'clutter'}
        out('\n=== Monte Carlo (%d maps), maps: %s ===\n%s', nMaps, scope{1}, hdr);
        for tc = techs
            for lv = 1:3
                sel = strcmp({RM.tech}, tc{1}) & [RM.level] == lv;
                if ~strcmp(scope{1}, 'all'), sel = sel & strcmp({RM.cfg}, scope{1}); end
                r = RM(sel);  s = r([r.success]);
                if isempty(r), continue; end
                v = arrayfun(@verdict, r, 'UniformOutput', false);
                if isempty(s)
                    st = repmat({sprintf('%-24s', '-')}, 1, 5);
                else
                    st = {q([s.arrival]), q([s.planLength]), q([s.clearance]), q([s.maxU]), q([s.effort])};
                end
                out('%-12s %-8s %4d | %6.1f %6d %6d %6d %6d | %-24s %-24s %-24s %-24s %-24s | %7.2f %7.2f\n', ...
                    tc{1}, lvlName{lv}, numel(r), 100 * mean([r.success]), sum(strcmp(v, 'UNSAFE')), ...
                    sum(strcmp(v, 'plan-infeasible')), sum(strcmp(v, 'not-converged')), ...
                    sum(strcmp(v, 'error')), st{:}, median([r.tPlan], 'omitnan'), median([r.tTrack], 'omitnan'));
            end
        end
    end
    f = figure('Visible', 'off', 'Position', [0 0 1200 800], 'Color', 'w');
    tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    stats = {@(r) 100 * mean([r.success]), 'success [%]'; ...
             @(r) 100 * mean(~[r.safe]), 'unsafe [%] (collision or left map)'; ...
             @(r) median([r(logical([r.success])).arrival]), 'median arrival of successes [s]'; ...
             @(r) median([r(logical([r.success])).maxU]), 'median peak |u| of successes'};
    for k = 1:4
        ax = nexttile(tl);  Y = zeros(3, 3);
        for t = 1:3
            for lv = 1:3
                Y(lv, t) = stats{k, 1}(RM(strcmp({RM.tech}, techs{t}) & [RM.level] == lv));
            end
        end
        b = bar(ax, Y);
        for t = 1:3, b(t).FaceColor = col(t, :);  b(t).EdgeColor = 'none'; end
        set(ax, 'XTickLabel', lvlName);  grid(ax, 'on');  title(ax, stats{k, 2});
        if k == 1, legend(ax, techs, 'Location', 'southoutside', 'Orientation', 'horizontal'); end
    end
    title(tl, sprintf('Monte Carlo, %d maps, double integrator', nMaps));
    save_png(f, fullfile(resDir, 'summary_mc.png'));
    close(f);
end
fprintf('Written: %s\n', fullfile(resDir, 'summary.txt'));

function s = verdict(r)
if ~r.ok, s = 'error';
elseif ~r.safe, s = 'UNSAFE';
elseif ~r.planOK, s = 'plan-infeasible';
elseif ~r.converged, s = 'not-converged';
else, s = 'success';
end
end

function plot_map(ax, M, R, T, lv, techs, col, lvlName)
hold(ax, 'on');  axis(ax, 'equal');  box(ax, 'on');
for k = 1:numel(M.obstacles)
    fill(ax, M.obstacles{k}(:, 1), M.obstacles{k}(:, 2), [0.72 0.72 0.75], 'EdgeColor', 'none');
end
lo = min(M.bbox);  hi = max(M.bbox);
h = gobjects(1, numel(techs));  tags = cell(1, numel(techs));
for t = 1:numel(techs)
    i = find(strcmp({R.tech}, techs{t}) & [R.level] == lv, 1);
    if isempty(i) || isempty(T(i).x), tags{t} = sprintf('%s: %s', techs{t}, verdict(R(i))); continue; end
    light = 0.45 * col(t, :) + 0.55;
    ref = T(i).ref;
    if size(ref, 2) > 80, ref = ref(:, round(linspace(1, size(ref, 2), 40))); end
    plot(ax, ref(1, :), ref(2, :), '--', 'Color', light, 'LineWidth', 1.0, ...
        'Marker', '.', 'MarkerSize', 9);
    h(t) = plot(ax, T(i).x(1, :), T(i).x(2, :), '-', 'Color', col(t, :), 'LineWidth', 1.6);
    r = R(i);
    tags{t} = sprintf('%s: %s, %.1f s, |u|max %.1f, clear. %.2f', techs{t}, verdict(r), ...
        r.arrival, r.maxU, r.clearance);
end
plot(ax, M.q0(1), M.q0(2), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
plot(ax, M.qT(1), M.qT(2), 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 6);
xlim(ax, [lo(1) hi(1)]);  ylim(ax, [lo(2) hi(2)]);
ok = isgraphics(h);
legend(ax, h(ok), tags(ok), 'Location', 'southoutside', 'FontSize', 8, 'Box', 'off');
title(ax, strjoin([{sprintf('%s speed (dashed dots: planned)', lvlName{lv})}, tags(~ok)], newline), 'Interpreter', 'none');
end

function save_png(f, file)
% A PNG held open by an image viewer cannot be overwritten: warn and go on.
try
    exportgraphics(f, file, 'Resolution', 130);
catch ME
    warning('report_comparison:png', 'Figure not written (%s): %s', file, ME.message);
end
end

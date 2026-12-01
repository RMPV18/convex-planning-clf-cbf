function C = plot_safe_chain(obstacles, seqV, opts)
%PLOT_SAFE_CHAIN  Figure style shared by the gcs_clf_cbf demos.
%
%   C = plot_safe_chain(obstacles, seqV, opts)   (draws on the current axes)
%
%   obstacles  cell of m x 2 polygons (true obstacles, drawn dark)
%   seqV       1 x N cell of vertex arrays: the safe convex sets of the
%              sequence, in order (each a different colour, stronger edge)
%   opts       optional fields (all default empty / false):
%     others    cell of vertex arrays not in the sequence (bland grey; the
%               following demos omit them, the planning demos show them)
%     dashed    1 x N logical: sets drawn with a dashed edge (planning demos
%               mark the FIRI bridges this way; following demos do not)
%     labels    1 x N cellstr/numbers written at the set centroids
%     x         2 x K executed path (thick black)
%     jumps     J x 4 [t from to betaH] with opts.t (1 x K): a cross at each
%               jump in the colour of the set it activates
%     targets   2 x N translated targets (pale yellow stars: a pure white
%               face prints black in exported figures)
%     crossings 2 x M planned polyline (grey circles, dashed)
%     q0, qT    start / goal markers;  box  [xmin xmax ymin ymax]
%   C          N x 3 colours of the sequence sets
%   Palette: Tableau 10 without its grey (colour-blind-aware, high contrast
%   against the dark obstacles, the grey background sets and the black path).

if nargin < 3, opts = struct(); end
get = @(f, d) getfield_default(opts, f, d);
pal = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; ...
       0.580 0.404 0.741; 0.549 0.337 0.294; 0.890 0.467 0.761; 0.737 0.741 0.133; ...
       0.090 0.745 0.812];
N = numel(seqV);
C = pal(mod(0:N-1, size(pal, 1)) + 1, :);
dashed = get('dashed', false(1, N));
hold on;  axis equal;  box on;
for V = reshape(get('others', {}), 1, [])     % row: a for loop over a cell runs over its columns
    fill(V{1}(:,1), V{1}(:,2), [0.93 0.93 0.93], 'EdgeColor', [0.78 0.78 0.78], 'LineWidth', 0.5);
end
for i = 1:N
    V = seqV{i};
    ls = '-';  if dashed(i), ls = '--'; end
    fill(V(:,1), V(:,2), C(i, :), 'FaceAlpha', 0.22, 'EdgeColor', C(i, :), 'LineWidth', 2, 'LineStyle', ls);
end
labels = get('labels', {});
for i = 1:numel(labels)
    c = mean(seqV{i}, 1);
    text(c(1), c(2), num2str(labels{i}), 'Color', 0.6 * C(i, :), 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center');
end
for k = 1:numel(obstacles)
    fill(obstacles{k}(:,1), obstacles{k}(:,2), [0.17 0.17 0.17], 'EdgeColor', 'none');
end
W = get('crossings', []);
if ~isempty(W)
    plot(W(1,:), W(2,:), '--o', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.2, ...
        'MarkerFaceColor', [0.85 0.85 0.85], 'MarkerSize', 5);
end
x = get('x', []);
if ~isempty(x), plot(x(1,:), x(2,:), 'k-', 'LineWidth', 3); end
J = get('jumps', []);  t = get('t', []);
for k = 1:size(J, 1)
    [~, i] = min(abs(t - J(k, 1)));
    plot(x(1, i), x(2, i), 'x', 'Color', C(J(k, 3), :), 'MarkerSize', 13, 'LineWidth', 3);
end
T = get('targets', []);
if ~isempty(T)
    plot(T(1,:), T(2,:), 'p', 'MarkerFaceColor', [1 0.93 0.55], 'MarkerEdgeColor', 'k', 'MarkerSize', 12, 'LineWidth', 1);
end
q = get('q0', []);  if ~isempty(q), plot(q(1), q(2), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 7); end
q = get('qT', []);  if ~isempty(q), plot(q(1), q(2), 'kd', 'MarkerFaceColor', 'k', 'MarkerSize', 8); end
bx = get('box', []);
if ~isempty(bx), axis(bx); end
end

function v = getfield_default(s, f, d)
if isfield(s, f), v = s.(f); else, v = d; end
end

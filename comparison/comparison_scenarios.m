function S = comparison_scenarios()
%COMPARISON_SCENARIOS  Hand-made 10 x 10 maps that stress one weakness each.
%
%   S = comparison_scenarios()
%
%   S  1 x 6 cell of maps with the benchmark_map fields used by
%      compare_track: cfg (scenario name), bbox (4 x 2), obstacles (cell
%      of m x 2 convex pieces, not inflated), q0, qT (2 x 1), plus note
%      (char: what the scenario tests). Obstacles may touch the bbox.
%
%   'slalom'  two 0.4-wide walls from opposite sides: two hairpin turns
%             around wall tips (PID corner cutting / overshoot at speed)
%   'needles' four 0.05-wide bars across the diagonal, thinner than the
%             DCP point spacing (~0.22) (discretisation between points)
%   'trap'    small block A just above the start-goal line, tall wall B
%             open only at the top: the closest facet of A for the
%             straight-line points is its bottom, but the shortest path
%             passes A above (DCP local minimum, side choice)
%   'gap25'   0.25 gap between two blocks, 1.0 detour at the top: closed
%             by the GCS-PID inflation (2 x 0.25) and the DCP margin
%             (2 x 0.15), open for GCS-CLF-CBF (no inflation)
%   'gap40'   same with a 0.4 gap: open for DCP-PID (0.1 left), closed for
%             GCS-PID; a slanted entry into a tight gap at speed
%   'open'    one obstacle in an open field: long free straight runs
%             (time-optimal references vs exponential CLF convergence)

box = @(x1, x2, y1, y2) [x1 y1; x2 y1; x2 y2; x1 y2];
bbox = [0 0; 10 0; 10 10; 0 10];
mk = @(name, obs, q0, qT, note) struct('cfg', name, 'bbox', bbox, 'obstacles', {obs}, ...
    'q0', q0, 'qT', qT, 'note', note);
R = @(th) [cos(th) -sin(th); sin(th) cos(th)];
bar = @(c, th) box(-1.25, 1.25, -0.025, 0.025) * R(th)' + c;
S = {
    mk('slalom', {box(2.8, 3.2, 0, 7), box(6.0, 6.4, 3, 10)}, [1.2; 1.2], [8.8; 8.8], ...
       'two hairpins around wall tips')
    mk('needles', {bar([2.6 2.6], -pi/4), bar([4.4 4.6], -pi/4 + 0.3), bar([6.2 6.0], -pi/4 - 0.3), ...
       bar([7.6 7.7], -pi/4)}, [1; 1], [9; 9], 'bars thinner than the DCP point spacing')
    mk('trap', {box(2, 3, 3.6, 6.6), box(4.5, 5.5, 0, 8.6)}, [0.7; 5], [9.3; 5], ...
       'closest facet of A leads to the long side')
    mk('gap25', {box(4.5, 5.5, 0, 4.875), box(4.5, 5.5, 5.125, 9)}, [1; 2], [9; 2], ...
       '0.25 gap, detour through the top')
    mk('gap40', {box(4.5, 5.5, 0, 4.8), box(4.5, 5.5, 5.2, 9)}, [1; 2], [9; 2], ...
       '0.4 gap, detour through the top')
    mk('open', {0.8 * [cos((0:5)' * pi/3) sin((0:5)' * pi/3)] + [5 5]}, [1; 1], [9; 9], ...
       'one obstacle, long straight runs')
    }';
end

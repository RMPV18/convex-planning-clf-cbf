function [seq, keep] = intersection_path_regions(path, regions_cs, q0, qT)
%INTERSECTION_PATH_REGIONS  Region sequence of an intersection-graph path.
%
%   [seq, keep] = intersection_path_regions(path, regions_cs, q0, qT)
%
%   path        {'s', 'i-j', 'j-k', ..., 't'} from ShortestPathProblem on the
%               graph of build_intersection_graph
%   regions_cs  cell of ConvexSet (the regions indexed in the vertex names)
%   q0, qT      start and goal: the first (last) region is the region of
%               the first (last) pair that contains q0 (qT); 's' and 't'
%               connect to the pairs of EVERY region containing them, so the
%               path may start or end by only touching a facet
%   seq         1 x (m'+1) region indices traversed, no repeats; the k-th
%               KEPT pair vertex is the facet between seq(k) and seq(k+1)
%   keep        1 x m logical over the m pair vertices of path: false for a
%               pair the path only touches without crossing (e.g. 'a-6',
%               '6-7', '6-8': the point on facet 6|7 is reached from region
%               6 and left into region 6, so 7 is never entered). Use
%               W = positions(:, 2:end-1); W = W(:, keep).

pairs = path(2:end-1);
e = cell2mat(cellfun(@(s) sscanf(s, '%d-%d')', pairs(:), 'UniformOutput', false));
m = size(e, 1);
assert(m >= 1, 'intersection_path_regions:path', 'The path has no pair vertex.');
seq = zeros(1, m + 1);
seq(1) = end_region(e(1, :), e(min(2, m), :), q0, regions_cs);
for k = 1:m-1
    seq(k+1) = intersect(e(k, :), e(k+1, :));
end
seq(m+1) = end_region(e(m, :), e(max(m-1, 1), :), qT, regions_cs);
% Pair k lies between seq(k) and seq(k+1); equal regions = touched only.
keep = seq(1:m) ~= seq(2:m+1);
seq = seq([true keep]);
assert(numel(seq) >= 1, 'intersection_path_regions:path', 'Empty region sequence.');
end

function r = end_region(ePair, eNext, q, regions_cs)
% Region of ePair containing q; if both contain it (q on their facet), the
% one not shared with the neighbouring pair (the path crosses into the other).
in = [regions_cs{ePair(1)}.contains(q, 1e-9), regions_cs{ePair(2)}.contains(q, 1e-9)];
if ~any(in)
    error('intersection_path_regions:end', 'Neither region %d nor %d of the end pair contains the point.', ...
        ePair(1), ePair(2));
end
r = ePair(in);
if numel(r) == 2 && ~isequal(ePair, eNext)       % q on the facet: keep the unshared region
    r = setdiff(ePair, eNext);
end
r = r(1);
end

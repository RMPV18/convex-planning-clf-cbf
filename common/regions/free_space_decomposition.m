function [regions, info] = free_space_decomposition(bbox, obstacles, minEdge)
%FREE_SPACE_DECOMPOSITION  Convex decomposition of 2-D free space.
%
%   regions = free_space_decomposition(bbox, obstacles)
%   [regions, info] = free_space_decomposition(bbox, obstacles, minEdge)
%
%   bbox       m x 2 vertices of the workspace polygon
%   obstacles  cell of m_k x 2 vertex arrays (possibly non-convex)
%   minEdge    optional scalar >= 0 (default 0 = off): VERTEX ENVELOPE.
%              Every obstacle edge (v1, v2) shorter than minEdge (two close
%              connected vertices) is replaced by ONE vertex p, the apex
%              where the lines of the two neighbouring edges meet beyond v1
%              and v2. The new obstacle contains the old one and the added
%              area, the triangle (v1, p, v2), is the least of any single
%              vertex replacing v1, v2 with the neighbouring edges kept.
%              Only applied when p lies outside the obstacle and within
%              2 minEdge of v1 and v2 (bounds how far a passage can narrow;
%              otherwise the edge is kept). Repeated
%              until no edge qualifies (clusters of close vertices collapse
%              one edge at a time). Removes the sliver regions a short edge
%              creates in the triangulation (they make LSE safe sets of
%              adjacent sets with no common point).
%   regions    cell of m_k x 2 vertex arrays: non-overlapping convex
%              polygons whose union is bbox minus the (enveloped) obstacles
%   info       struct: nCollapsed (edges replaced), addedArea (total area
%              added to the obstacles)
%
%   Method (Hertel-Mehlhorn style): constrained triangulation of the free
%   space, then greedy merging of edge-adjacent pieces while the union
%   stays convex. The count is small but not guaranteed minimal.

pbox = polyshape(bbox(:,1), bbox(:,2));
pobs = polyshape();
for k = 1:numel(obstacles)
    pk = polyshape(obstacles{k}(:,1), obstacles{k}(:,2));
    if ~isempty(pk.Vertices)
        pobs = union(pobs, pk);
    end
end
if nargin < 3, minEdge = 0; end
assert(isscalar(minEdge) && minEdge >= 0, 'free_space_decomposition:minEdge', 'minEdge must be a scalar >= 0.');
info = struct('nCollapsed', 0, 'addedArea', 0);
if minEdge > 0 && pobs.NumRegions > 0
    a0 = area(pobs);
    [pobs, info.nCollapsed] = envelope_short_edges(pobs, minEdge);
    info.addedArea = area(pobs) - a0;
end

pfree = subtract(pbox, pobs);
if isempty(pfree.Vertices)
    error('free_space_decomposition:empty', 'Free space is empty.');
end

% Triangulation (handles multiply-connected polygons)
T = triangulation(pfree);
tris = T.ConnectivityList;
pts  = T.Points;
triNeighbors = neighbors(T);              % nTri x 3, NaN where no neighbor

nTri = size(tris,1);
polys = cell(nTri,1);
adj = cell(nTri,1);                       % neighbor index sets, updated while merging
for i = 1:nTri
    polys{i} = pts(tris(i,:), :);
    nb = triNeighbors(i,:);
    adj{i} = nb(~isnan(nb));
end

active = true(nTri,1);
changed = true;
while changed
    changed = false;
    for i = find(active)'
        if ~active(i), continue; end
        for j = adj{i}(active(adj{i}))    % active neighbors of piece i
            merged = try_merge_convex(polys{i}, polys{j});
            if ~isempty(merged)
                polys{i} = merged;
                active(j) = false;

                % merge adjacency lists, drop self and dead refs
                newAdj = unique([adj{i}, adj{j}]);
                newAdj(newAdj==i | newAdj==j) = [];
                adj{i} = newAdj;

                % redirect any list pointing to j -> i
                for k = find(active)'
                    adj{k}(adj{k}==j) = i;
                    adj{k} = unique(adj{k});
                    adj{k}(adj{k}==k) = [];
                end

                changed = true;
                break;                    % restart neighbor scan for i
            end
        end
    end
end

regions = polys(active);
end


function [p, nTot] = envelope_short_edges(p, dmin)
% Vertex envelope of every connected obstacle component (outer boundary;
% holes, i.e. free pockets enclosed by obstacles, are kept unchanged).
comps = regions(p);
p = polyshape();  nTot = 0;
for c = 1:numel(comps)
    hs = holes(comps(c));
    V = rmholes(comps(c)).Vertices;
    [V, nc] = collapse_short_edges(V, dmin);
    q = polyshape(V(:,1), V(:,2));
    for h = 1:numel(hs), q = subtract(q, hs(h)); end
    p = union(p, q);  nTot = nTot + nc;
end
end

function [V, nc] = collapse_short_edges(V, dmin)
% Shortest qualifying edge first, one collapse per pass, until none qualifies.
nc = 0;
sa = sign(sum(V(:,1) .* V([2:end 1],2) - V([2:end 1],1) .* V(:,2)));   % +1 CCW, -1 CW
while size(V,1) > 3
    m = size(V,1);
    L = vecnorm(V([2:m 1],:) - V, 2, 2);          % edge k: V(k) -> V(k+1)
    [Ls, ord] = sort(L);
    done = true;
    for k = ord(Ls < dmin)'
        i0 = mod(k-2, m) + 1;  i1 = k;  i2 = mod(k, m) + 1;  i3 = mod(k+1, m) + 1;
        d1 = V(i1,:) - V(i0,:);  d2 = V(i2,:) - V(i3,:);   % neighbouring edges, extended beyond v1 / v2
        M = [d1' -d2'];
        if abs(det(M)) <= 1e-12 * norm(d1) * norm(d2), continue; end   % parallel: no apex
        st = M \ (V(i2,:) - V(i1,:))';
        pa = V(i1,:) + st(1) * d1;
        e = V(i2,:) - V(i1,:);  cr = e(1) * (pa(2) - V(i1,2)) - e(2) * (pa(1) - V(i1,1));
        if any(st < 0) || sa * cr > 0 || norm(pa - V(i1,:)) > 2 * dmin || norm(pa - V(i2,:)) > 2 * dmin
            continue                              % apex behind, inside the obstacle, or too far
        end
        V(i1,:) = pa;  V(i2,:) = [];  nc = nc + 1;
        done = false;  break
    end
    if done, break; end
end
end

function mergedVerts = try_merge_convex(polyA, polyB)
% Union of two polygons if it is a single convex polygon without holes,
% otherwise [].
mergedVerts = [];
pu = union(polyshape(polyA(:,1), polyA(:,2)), polyshape(polyB(:,1), polyB(:,2)));
if pu.NumRegions ~= 1 || pu.NumHoles ~= 0
    return;                               % not adjacent along an edge
end
V = pu.Vertices;
V = V(~any(isnan(V),2), :);
if size(V,1) < 3 || ~is_convex_polygon(V)
    return;
end
mergedVerts = V;
end


function tf = is_convex_polygon(V)
% Convexity of a simple polygon with ordered vertices V (m x 2).
m = size(V,1);
signs = zeros(m,1);
for k = 1:m
    e1 = V(mod(k,m)+1,:) - V(k,:);
    e2 = V(mod(k+1,m)+1,:) - V(mod(k,m)+1,:);
    signs(k) = sign(e1(1)*e2(2) - e1(2)*e2(1));
end
tf = all(signs >= 0) || all(signs <= 0);
end

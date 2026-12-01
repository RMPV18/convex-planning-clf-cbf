function Pl = benchmark_plan(M, gcsParams)
%BENCHMARK_PLAN  Decomposition and planning of every benchmark technique on
%   one map (benchmark_map); targets are placed later (benchmark_track),
%   since they depend on the tuned margin mu.
%
%   Pl = benchmark_plan(M, gcsParams)
%
%   M          benchmark_map output (obstacles are NOT inflated)
%   gcsParams  GcsMotionPlanner parameters of the GCS (Bezier) version
%
%   Decomposition: short obstacle edges are enveloped
%   (free_space_decomposition, minEdge = 0.1).
%   Pl.regions, pieces (convex obstacle pieces), firiTable (shared
%     decomposition, offline)
%   Pl.chain, W, pos (SPP crossing points / polyline [q0 W qT]) : MAIN,
%     MAIN-OD;  Pl.chainSeed : ONLINE (build_seed_chain, target placement)
%   Pl.chainG, qG (K x 2 GCS trajectory samples) : GCS
%   Pl.time  struct decomp, spp, chain, seed, gcs [s]
%   Pl.err   struct spp, gcs: '' or the error message of that stage (a
%            failed stage disables the techniques that use it)

rng(M.seed);                                    % GCS rounding is randomised: reproducible plans
minEdge = 0.1;
Pl = struct('regions', {{}}, 'pieces', {{}}, 'firiTable', [], 'chain', [], 'W', [], 'pos', [], ...
    'chainSeed', [], 'chainG', [], 'qG', [], ...
    'time', struct('decomp', 0, 'spp', 0, 'chain', 0, 'seed', 0, 'gcs', 0), ...
    'err', struct('decomp', '', 'spp', '', 'gcs', ''));
try
    t0 = tic;
    Pl.regions = sort_regions(free_space_decomposition(M.bbox, M.obstacles, minEdge), M.q0);
    nbr = adjacent_regions(Pl.regions);
    rcs = cellfun(@(v) ConvexSet.polygon(v), Pl.regions, 'UniformOutput', false);
    Pl.pieces = convex_obstacle_pieces(M.obstacles);
    Pl.firiTable = firi_bridge_table(Pl.regions, nbr, Pl.pieces);
    Pl.time.decomp = toc(t0);
catch ME
    Pl.err.decomp = ME.message;  Pl.err.spp = ME.message;  Pl.err.gcs = ME.message;  return
end
try
    t0 = tic;
    g = build_intersection_graph(M.q0, M.qT, rcs, nbr);
    [path, Pl.pos] = ShortestPathProblem(g, 's', 't').solve(false);
    [seq, keep] = intersection_path_regions(path, rcs, M.q0, M.qT);
    Pl.W = Pl.pos(:, 2:end-1);  Pl.W = Pl.W(:, keep);     % crossed facets only
    Pl.time.spp = toc(t0);
    t0 = tic;
    Pl.chain = build_safe_chain(Pl.regions, seq, Pl.pieces, struct(), Pl.firiTable);
    Pl.time.chain = toc(t0);
    t0 = tic;
    Pl.chainSeed = build_seed_chain(Pl.regions, seq);
    Pl.time.seed = toc(t0);
catch ME
    Pl.err.spp = ME.message;
end
try
    t0 = tic;
    [gpath, ~, ~, ginfo] = GcsMotionPlanner(rcs, M.q0, M.qT, gcsParams).solve(false);
    seqG = cellfun(@str2double, gpath(2:end-1));
    Pl.chainG = build_safe_chain(Pl.regions, seqG, Pl.pieces, struct(), Pl.firiTable);
    Pl.qG = ginfo.trajectory.sample.q;
    Pl.time.gcs = toc(t0);
catch ME
    Pl.err.gcs = ME.message;
end
end

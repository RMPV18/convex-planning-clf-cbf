%% TEST_SHORTEST_PATH_TURN  Self-check of ShortestPathProblemTurn on a toy graph.
% s = (0,0), t = (4,0). Route A: s -> a = (2,1) -> t (length 4.472, one
% sharp turn |(2,-1) - (2,1)| = 2). Route B: s -> b1 = (4/3,-0.9) -> b2 =
% (8/3,-0.9) -> t (length 4.551, two mild turns of 0.9 each = 1.8).
% Checks: lambda = 0 reproduces ShortestPathProblem (route A, same cost);
% lambda = 1 picks route B with cost length + turn and a zero gap (the
% point sets make the relaxation exact); cost_terms matches the costs.
% Requires YALMIP + a conic solver.

g = GraphOfConvexSets();
g.add_vertex('s', ConvexSet.point([0; 0]));   g.add_vertex('t', ConvexSet.point([4; 0]));
g.add_vertex('a', ConvexSet.point([2; 1]));
g.add_vertex('b1', ConvexSet.point([4/3; -0.9]));  g.add_vertex('b2', ConvexSet.point([8/3; -0.9]));
g.add_edge('s', 'a');  g.add_edge('a', 't');
g.add_edge('s', 'b1');  g.add_edge('b1', 'b2');  g.add_edge('b2', 't');
tol = 1e-5;

[p0, X0, c0] = ShortestPathProblem(g, 's', 't').solve(false);
[p1, X1, c1, i1] = ShortestPathProblemTurn(g, 's', 't', 0).solve(false);
assert(isequal(p0, {'s', 'a', 't'}) && isequal(p1, p0), 'test_shortest_path_turn:lambda0path', ...
    'lambda = 0 must take route A, as the main planner.');
assert(abs(c1 - c0) < tol && abs(i1.optimality_gap) < tol, 'test_shortest_path_turn:lambda0cost', ...
    'lambda = 0 cost %.6f differs from the main cost %.6f (gap %.2e).', c1, c0, i1.optimality_gap);

[p2, X2, c2, i2] = ShortestPathProblemTurn(g, 's', 't', 1).solve(false);
[len2, turn2] = ShortestPathProblemTurn.cost_terms(X2);
assert(isequal(p2, {'s', 'b1', 'b2', 't'}), 'test_shortest_path_turn:lambda1path', ...
    'lambda = 1 must take route B (got %s).', strjoin(p2, ' -> '));
assert(abs(len2 - (2 * hypot(4/3, 0.9) + 4/3)) < tol && abs(turn2 - 1.8) < tol && abs(c2 - (len2 + turn2)) < tol, ...
    'test_shortest_path_turn:lambda1cost', 'Route B cost terms wrong: length %.6f, turn %.6f, cost %.6f.', len2, turn2, c2);
assert(abs(i2.optimality_gap) < tol, 'test_shortest_path_turn:gap', ...
    'Relaxation not exact on point sets: gap %.2e.', i2.optimality_gap);
[lenA, turnA] = ShortestPathProblemTurn.cost_terms(X0);
fprintf(['test_shortest_path_turn passed: lambda 0 -> A (length %.4f, turn %.4f), ' ...
    'lambda 1 -> B (length %.4f, turn %.4f, cost %.4f, gap %.1e)\n'], lenA, turnA, len2, turn2, c2, i2.optimality_gap);

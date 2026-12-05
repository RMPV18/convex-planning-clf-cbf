classdef ShortestPathProblemTurn < ShortestPathProblem
    % SHORTESTPATHPROBLEMTURN  SPP in GCS (ShortestPathProblem) with a
    % convex penalty on the change of direction at every intermediate
    % vertex (turn-penalty version of the gcs_clf_cbf planner).
    %
    %   spp = ShortestPathProblemTurn(graph, source, target, lambda)
    %   [path, positions, cost, info] = spp.solve(verbose)
    %
    %   lambda  scalar >= 0: weight of the turn term relative to the length
    %           term (weight 1); lambda = 0 gives the main planner's costs
    %
    % Cost of a path x_0 = q0, x_1, ..., x_n = qT through the chosen vertices:
    %   J = sum_i |x_{i+1} - x_i|  +  lambda * sum_{i=1}^{n-1} |d_i - d_{i-1}|,
    %   d_i = x_{i+1} - x_i  (vector of edge i: head minus tail).
    % The two vectors of each turn term belong to consecutive edges: the
    % head of edge i-1 is the tail of edge i (vertex x_i). |d_i - d_{i-1}| =
    % |x_{i+1} - 2 x_i + x_{i-1}| is a norm of an affine map, so the problem
    % stays convex. It grows with the turn angle and with the change of
    % segment length (both are jumps of the CLF tracker's speed reference).
    %
    % Relaxation (perspective form, as in ShortestPathProblem): the vector of
    % edge e is d_e = pv_e - pu_e (= y_e (x_head - x_tail)). At an
    % intermediate vertex w, D_in(w) = sum_{e into w} d_e and D_out(w) =
    % sum_{f out of w} d_f, and a slack tau_w with |D_out - D_in| <= tau_w
    % (SOC) enters the objective as lambda * tau_w. For a 0/1 solution, flow
    % conservation with in-degree <= 1 leaves exactly the incoming edge e
    % and the outgoing edge f of the path in the sums, so tau_w = |d_f -
    % d_e|: the exact turn of the path. (One cone per edge pair (e, f)
    % instead would charge |d_e| for every pair whose f is not on the path,
    % so it would not be exact.) Source and target have no turn: start and
    % goal are at rest.
    %
    % Rounding is the parent's (greedy on y). The restriction re-optimizes
    % the positions on the rounded path with the same cost J.

    properties
        lambda (1,1) double {mustBeNonnegative, mustBeFinite} = 1
    end

    methods
        function obj = ShortestPathProblemTurn(graph, source, target, lambda)
            obj@ShortestPathProblem(graph, source, target);
            if nargin >= 4, obj.lambda = lambda; end
        end

        function [y_val, cost] = solve_relaxation(obj, verbose)
            if nargin < 2, verbose = false; end
            g = obj.graph;
            nE = g.num_edges();
            dim = g.vertices(g.vertex_names{1}).dim;

            y  = sdpvar(nE, 1, 'full');           % relaxed edge indicators, in [0,1]
            pu = sdpvar(dim, nE, 'full');         % perspective point of each edge's tail
            pv = sdpvar(dim, nE, 'full');         % perspective point of each edge's head
            l  = sdpvar(nE, 1, 'full');           % edge length slack
            Constraints = [0 <= y <= 1];
            Objective = 0;
            for e = 1:nE
                Xu = g.vertices(g.edges{e,1});
                Xv = g.vertices(g.edges{e,2});
                Constraints = [Constraints, Xu.perspective_constraints(pu(:,e), y(e)), ...
                    Xv.perspective_constraints(pv(:,e), y(e)), cone(pv(:,e) - pu(:,e), l(e))]; %#ok<AGROW>
                Objective = Objective + l(e);
            end

            inner = setdiff(g.vertex_names, {obj.source, obj.target}, 'stable');
            tau = sdpvar(numel(inner), 1, 'full');   % turn slack of each intermediate vertex
            for i = 1:g.num_vertices()
                v = g.vertex_names{i};
                out_idx = g.outgoing_edges(v);
                in_idx  = g.incoming_edges(v);
                out_sum = obj.sum_or_zero(y, out_idx);
                in_sum  = obj.sum_or_zero(y, in_idx);
                if strcmp(v, obj.source)
                    Constraints = [Constraints, out_sum - in_sum == 1]; %#ok<AGROW>
                elseif strcmp(v, obj.target)
                    Constraints = [Constraints, out_sum - in_sum == -1]; %#ok<AGROW>
                else
                    Constraints = [Constraints, out_sum - in_sum == 0, in_sum <= 1, ...
                        obj.sum_cols_or_zero(pu, out_idx, dim) == obj.sum_cols_or_zero(pv, in_idx, dim)]; %#ok<AGROW>
                    w = find(strcmp(inner, v));
                    Dout = obj.sum_cols_or_zero(pv, out_idx, dim) - obj.sum_cols_or_zero(pu, out_idx, dim);
                    Din  = obj.sum_cols_or_zero(pv, in_idx, dim) - obj.sum_cols_or_zero(pu, in_idx, dim);
                    Constraints = [Constraints, cone(Dout - Din, tau(w))]; %#ok<AGROW>
                end
            end
            Objective = Objective + obj.lambda * sum(tau);

            diagnostics = optimize(Constraints, Objective, sdpsettings('verbose', double(verbose)));
            if diagnostics.problem ~= 0
                warning('ShortestPathProblemTurn:relaxation', ...
                    'Solver reported an issue solving the relaxation: %s', diagnostics.info);
            end
            y_val = value(y);
            cost  = value(Objective);
        end

        function [positions, cost] = solve_restriction(obj, path, verbose)
            if nargin < 3, verbose = false; end
            g = obj.graph;
            n = numel(path);
            X = sdpvar(g.vertices(path{1}).dim, n, 'full');
            Constraints = [];
            for i = 1:n
                Constraints = [Constraints, g.vertices(path{i}).constraints(X(:,i))]; %#ok<AGROW>
            end
            Objective = 0;
            for i = 1:n-1
                Objective = Objective + norm(X(:,i+1) - X(:,i), 2);
            end
            for i = 2:n-1
                Objective = Objective + obj.lambda * norm(X(:,i+1) - 2 * X(:,i) + X(:,i-1), 2);
            end
            diagnostics = optimize(Constraints, Objective, sdpsettings('verbose', double(verbose)));
            if diagnostics.problem ~= 0
                warning('ShortestPathProblemTurn:restriction', ...
                    'Solver reported an issue solving the restriction: %s', diagnostics.info);
            end
            positions = value(X);
            cost = value(Objective);
        end
    end

    methods (Static)
        function [len, turn] = cost_terms(positions)
            % Length and (unweighted) turn terms of a polyline (dim x n).
            len = sum(vecnorm(diff(positions, 1, 2)));
            turn = sum(vecnorm(diff(positions, 2, 2)));
        end
    end
end

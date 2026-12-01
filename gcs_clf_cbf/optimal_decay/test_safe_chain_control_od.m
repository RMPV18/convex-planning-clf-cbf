function test_safe_chain_control_od()
%TEST_SAFE_CHAIN_CONTROL_OD  Copy of the main test_safe_chain_control for the
%   optimal-decay controller safe_chain_control_od (5. omega(x) finite):
%   1. exact Jacobian dk/dx vs central differences (relative error);
%   2. both top-level conditions hold strictly (aux.topViol < 0);
%   3. backstepping constraint met (aux.bsViol <= 0);
%   4. small-sig limit: k approaches the closed-form CLF-CBF QP solution.
%   Random states in a random bounded polygon, targets with h > 0.

rng(7);
th = sort(2 * pi * rand(1, 7));
A = [cos(th') sin(th')];  b = 2 + rand(7, 1);    % bounded polygon around 0
S = struct('A', A, 'b', b);
for im = 1
    P = safe_chain_params_od(struct('kappa', 20));
    maxJ = 0;  maxTop = -inf;  maxBs = -inf;  nIn = 0;
    while nIn < 400
        x = 3 * (2 * rand(2, 1) - 1);  xh = 3 * (2 * rand(2, 1) - 1);
        if lse_cbf(x, A, b, P.kappa) <= 1e-3 || lse_cbf(xh, A, b, P.kappa) <= 1e-3, continue; end
        nIn = nIn + 1;
        s = [x; randn(2, 1)];
        [~, aux] = safe_chain_control_od(s, xh, S, 1.5, P);
        assert(isfinite(aux.omega), 'Non-finite omega.');
        Jfd = zeros(2);  d = 1e-6;
        for j = 1:2
            sp = s;  sm = s;  sp(j) = sp(j) + d;  sm(j) = sm(j) - d;
            [~, ap] = safe_chain_control_od(sp, xh, S, 1.5, P);
            [~, am] = safe_chain_control_od(sm, xh, S, 1.5, P);
            Jfd(:, j) = (ap.k - am.k) / (2 * d);
        end
        maxJ = max(maxJ, norm(aux.J - Jfd) / max(1, norm(Jfd)));
        maxTop = max(maxTop, aux.topViol / max(1, norm(x - xh)^2));
        maxBs = max(maxBs, aux.bsViol);
    end
    fprintf('optimal decay: Jacobian rel err %.2e | max top-level violation %.2e | max backstep viol %.2e\n', ...
        maxJ, maxTop, maxBs);
    assert(maxJ < 1e-5, 'Exact Jacobian disagrees with finite differences (%.2e).', maxJ);
    assert(maxTop < 0, 'Top-level CLF/CBF condition violated (%.2e).', maxTop);
    assert(maxBs < 1e-9, 'Backstepping constraint violated (%.2e).', maxBs);
end
% Small sig: CLF-only region -> k = -gamma_bar (x - x_hat) as the QP.
P = safe_chain_params_od(struct('uf_depth', 6, 'kappa', 20));
[~, aux] = safe_chain_control_od([0.2; 0.1; 0; 0], [0; 0], S, 1, P);
assert(norm(aux.k + P.gamma_bar * [0.2; 0.1]) < 0.1 * norm([0.2; 0.1]), 'Small-sig limit off.');
% At the target: k = 0, finite Jacobian.
[~, aux] = safe_chain_control_od([0.3; 0.3; 0; 0], [0.3; 0.3], S, 1, P);
assert(all(aux.k == 0) && all(isfinite(aux.J(:))), 'Controller undefined at the target.');
fprintf('test_safe_chain_control_od: all checks passed.\n');
end

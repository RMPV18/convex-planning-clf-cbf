function [h, gh, Hh] = lse_cbf(x, A, b, kappa)
%LSE_CBF  Smooth CBF of a polytope {x : A x <= b} (log-sum-exp).
%   [h, gh, Hh] = lse_cbf(x, A, b, kappa)
%   h(x) = -(1/kappa) ln sum_i exp(kappa (a_i'x - b_i)),  gh = grad h,
%   Hh = Hessian = -kappa A'(diag(w) - w w')A, w = softmax weights.
%   h is concave and h >= 0 implies A x <= b (under-approximation that
%   tightens as kappa grows: h >= min_i(b_i - a_i'x) - ln(m)/kappa).
gi = A * x - b;          % a_i'x - b_i (<= 0 inside)
gmax = max(gi);
ex = exp(kappa * (gi - gmax));
w = ex / sum(ex);
h = -(gmax + log(sum(ex)) / kappa);
gh = -A.' * w;
if nargout > 2
    Aw = A.' * w;
    Hh = -kappa * (A.' * (w .* A) - Aw * Aw.');
end
end

function P = safe_chain_params_od(user)
%SAFE_CHAIN_PARAMS_OD  Parameters of the OPTIMAL-DECAY version: the main
%   safe_chain_params (defaults and checks) plus the two optimal-decay
%   fields of safe_chain_control_od (Ong et al., OD-CBF Eq. 13).
%
%   P = safe_chain_params_od()                    defaults
%   P = safe_chain_params_od(struct('od_p', 0.2)) overrides single fields
%
%   od_p      (1)  weight p > 0 of the decay cost p (omega - theta_d)^2 / 2
%   od_theta  (1)  desired decay theta_d >= 0
%   Every other field: safe_chain_params.

if nargin < 1, user = struct(); end
od = struct('od_p', 1, 'od_theta', 1);
for f = fieldnames(od)'
    if isfield(user, f{1}), od.(f{1}) = user.(f{1});  user = rmfield(user, f{1}); end
end
if ~(isscalar(od.od_p) && od.od_p > 0 && isscalar(od.od_theta) && od.od_theta >= 0)
    error('safe_chain:params', 'Require od_p > 0 and od_theta >= 0.');
end
P = safe_chain_params(user);
P.od_p = od.od_p;  P.od_theta = od.od_theta;
end

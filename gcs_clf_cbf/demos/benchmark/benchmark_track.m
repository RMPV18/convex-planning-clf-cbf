function [res, out, tg] = benchmark_track(Pl, M, tech, model, params, onlineOpts)
%BENCHMARK_TRACK  Targets + tracking of one technique on one planned map
%   and one system model, with the benchmark metrics.
%
%   [res, out, tg] = benchmark_track(Pl, M, tech, model, params, onlineOpts)
%
%   Pl, M       benchmark_plan / benchmark_map outputs
%   tech        'MAIN' | 'MAIN-OD' | 'ONLINE' | 'GCS'
%   model       'double_integrator' : zdot = u
%               'satellite_cw'      : in-plane Clohessy-Wiltshire relative
%                                     motion about (5,5), x radial, y along
%                                     track: zdot = [3n^2 (x1-5) + 2n z2;
%                                     -2n z1] + u, n = 0.06 rad/s (time-
%                                     scaled: n t over a run ~ 1 rad, as a
%                                     slow LEO manoeuvre over a large
%                                     fraction of an orbit)
%               'drag'              : zdot = -0.4 |z| z + u (quadratic drag,
%                                     planar drone / hovercraft)
%   params      safe_chain_params overrides (tuned per technique;
%               safe_chain_params_od for MAIN-OD: od_p, od_theta allowed)
%   onlineOpts  options of the ONLINE tracker
%
%   res: tech, model, ok (no error), err (message), stage ('plan' |
%   'targets' | 'track' | ''), converged, collision (executed path enters
%   an obstacle: path_clearance < 0), leftSet (left the active safe set),
%   h1neg (min h1 < 0), safe (= ok and none of the three), success (safe
%   and converged), arrival [s], length, clearance, maxU, effort (int |u|^2
%   dt), minH1, nJumps, tPlan (planning stages of this technique +
%   targets), tTrack (tracking wall-clock); out: tracker output ([] on
%   error); tg: targets used.

res = struct('tech', tech, 'model', model, 'ok', false, 'err', '', 'stage', '', ...
    'converged', false, 'collision', false, 'leftSet', false, 'h1neg', false, 'safe', false, ...
    'success', false, 'arrival', NaN, 'length', NaN, 'clearance', NaN, 'maxU', NaN, ...
    'effort', NaN, 'minH1', NaN, 'nJumps', 0, 'tPlan', NaN, 'tTrack', NaN);
out = [];  tg = [];
switch model
    case 'double_integrator', params.drift = [];
    case 'satellite_cw', n = 0.06;  params.drift = @(x, z) [3 * n^2 * (x(1) - 5) + 2 * n * z(2); -2 * n * z(1)];
    case 'drag', params.drift = @(x, z) -0.4 * norm(z) * z;
    otherwise, error('benchmark_track:model', 'Unknown model "%s".', model);
end
if strcmp(tech, 'MAIN-OD'), P = safe_chain_params_od(params); else, P = safe_chain_params(params); end
z0 = [0; 0];
if strcmp(tech, 'GCS'), perr = Pl.err.gcs; else, perr = Pl.err.spp; end
if ~isempty(perr), res.err = perr;  res.stage = 'plan';  return; end
res.stage = 'targets';
try
    t0 = tic;
    switch tech
        case {'MAIN', 'MAIN-OD'}
            [tg, ~, ~, sig] = chain_targets(Pl.chain, Pl.W, M.q0, M.qT, P);
            res.tPlan = Pl.time.spp + Pl.time.chain + toc(t0);
            res.stage = 'track';
            if strcmp(tech, 'MAIN')
                out = double_integrator_safe_chain_clf_cbf(Pl.chain.sets, tg, M.q0, z0, P, sig);
            else
                out = double_integrator_safe_chain_od_clf_cbf(Pl.chain.sets, tg, M.q0, z0, P, sig);
            end
        case 'ONLINE'
            [tg, ~, ~, sig] = chain_targets(Pl.chainSeed, Pl.W, M.q0, M.qT, P);
            res.tPlan = Pl.time.spp + Pl.time.seed + toc(t0);
            res.stage = 'track';
            out = double_integrator_online_firi_clf_cbf(tg, Pl.pieces, [0 10; 0 10], M.q0, z0, P, onlineOpts, sig);
        case 'GCS'
            [tg, ~, ~, sig] = gcs_trajectory_targets(Pl.chainG, Pl.qG, M.qT, P);
            res.tPlan = Pl.time.gcs + toc(t0);
            res.stage = 'track';
            out = double_integrator_safe_chain_clf_cbf(Pl.chainG.sets, tg, M.q0, z0, P, sig);
        otherwise
            error('benchmark_track:tech', 'Unknown technique "%s".', tech);
    end
catch ME
    res.err = ME.message;  return
end
v = out.verification;
res.ok = true;  res.stage = '';
res.tTrack = out.wallTime;
res.converged = v.converged;
res.clearance = path_clearance(out.x, M.obstacles);
res.collision = res.clearance < 0;
res.leftSet = v.minMargin < -1e-9;
res.h1neg = v.minH1 < -1e-9;
res.safe = ~(res.collision || res.leftSet || res.h1neg);
res.success = res.safe && res.converged;
res.arrival = out.t(end);
res.length = sum(vecnorm(diff(out.x, 1, 2)));
res.maxU = max(vecnorm(out.u));
res.effort = trapz(out.t, sum(out.u.^2, 1));
res.minH1 = v.minH1;  res.nJumps = v.nJumps;
end

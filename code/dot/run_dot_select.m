function run_dot_select(work, T_NEG, noise_level)
% RUN_DOT_SELECT  Module 1b: measurement (channel) selection with defences (b)-(d) and the rescue ladder (stage2_select_s2g.m).
%   run_dot_select(work)          % T_NEG = 0.25281478322759271 and noise level 0.01, the values of the released cases
% Inputs in work/: stepA.json, mesh.mat, layouts.mat, forward_La.mat, noise_La_<level>.mat (created if absent),
%   case_summary.json (tier, record only).
% Outputs in work/: select.mat (S, keep_rows) and select.json. keep_rows (one per link row) defines the measurement rows of
%   the data y and of the Jacobian.
if nargin < 2 || isempty(T_NEG), T_NEG = 0.25281478322759271; end
if nargin < 3 || isempty(noise_level), noise_level = 0.01; end
meta = load(fullfile(work, 'dot_inputs.mat'), 'mode');
assert(strcmp(meta.mode, 'recompute'), 'run_dot_select: use a fresh recompute work folder');
assert(~strcmp(getenv('S2G_TEST_FORCE_RESCUE'), '1'), ...
    'run_dot_select: clear S2G_TEST_FORCE_RESCUE to use the standard selection rules');
assert(isfile(fullfile(work, 'forward_La.mat')), 'run_dot_select: run the La forward model first');
G = load(fullfile(work, 'mesh.mat'), 'cfg');
stage2_select_s2g(G.cfg.case_id, work, T_NEG, noise_level, case_tier(work));
end

function tier = case_tier(work)
tier = ''; f = fullfile(work, 'case_summary.json');
if isfile(f), s = jsondecode(fileread(f)); if isfield(s, 'compression_tier'), tier = s.compression_tier; end, end
end

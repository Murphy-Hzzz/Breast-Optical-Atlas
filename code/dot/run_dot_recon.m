function run_dot_recon(work, out_dir, varargin)
% RUN_DOT_RECON  Module 3: Jacobian + the five reconstructions with L-curve selection and criteria c1-c8 (stage2_recon_s2g.m,
% release v2.1 lambda rule: lambda_O never steers the lambda_L grid).
%   run_dot_recon(work, out_dir)                           % noisy data
%   run_dot_recon(work, out_dir, 'noisefree_also', true)   % also the noise-free sweeps (done for the 12 control cases)
% Options: 'noise_level' (0.01), 'noisefree_also' (false), 'tier' (default: compression_tier of work/case_summary.json).
% Inputs in work/: mesh.mat, layouts.mat, select.mat, forward_La.mat, noise_La_0.01.mat, nirfast_La/ (from run_dot_forward and
%   run_dot_select, or from dot_prepare_case(..., 'published')).
% Outputs in out_dir (new or empty folder): recon_all.mat, recon_summary.json, summary_rows.csv (same content layout as the
%   released DOT_Recon/recon/ files) and branch_record.json (first pass and extension decision of each lambda search).
p = inputParser;
p.addParameter('noise_level', 0.01); p.addParameter('noisefree_also', false); p.addParameter('tier', '');
p.parse(varargin{:}); o = p.Results;
if isfolder(out_dir)
    entries = dir(out_dir);
    assert(all(ismember({entries.name}, {'.', '..'})), 'run_dot_recon: output folder %s is not empty', out_dir);
end
Sel = load(fullfile(work, 'select.mat'), 'S');
assert(isequal(Sel.S.noise_level, o.noise_level), ...
    'run_dot_recon: noise_level must match the noise level used for channel selection');
G = load(fullfile(work, 'mesh.mat'), 'cfg');
tier = o.tier; if isempty(tier), tier = case_tier(work); end
stage2_recon_s2g(G.cfg.case_id, work, out_dir, o.noise_level, logical(o.noisefree_also), tier);
end

function tier = case_tier(work)
tier = ''; f = fullfile(work, 'case_summary.json');
if isfile(f), s = jsondecode(fileread(f)); if isfield(s, 'compression_tier'), tier = s.compression_tier; end, end
end

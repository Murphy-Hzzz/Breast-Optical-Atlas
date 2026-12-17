function run_dot_forward(work, variant, noise_level)
% RUN_DOT_FORWARD  Module 1a: CW forward model on the released fine mesh (homogeneous and heterogeneous NIRFAST 9.1 models)
% for one optode layout, followed by the measurement noise.
%   run_dot_forward(work)                 % layout 'La' (used in all released cases), noise level 0.01
%   run_dot_forward(work, 'La', 0.01)
% Inputs (dot_prepare_case): work/mesh.mat (M, optics, cfg), work/layouts.mat (L.<variant>), work/stepA.json.
% Outputs in work/:
%   nirfast_<variant>/          NIRFAST text model files <CASE>_<variant>[_hom].* (the Jacobian reads the _hom files)
%   forward_<variant>.mat       noise-free amplitudes amp_het / amp_hom, signed values sgn_het / sgn_hom, link, optode
%                               positions written and used, field negativity, link window (in_R100), floor_value
%   noise_<variant>_<level>.mat amp_het_noisy = amp_het (1 + level e), e ~ N(0, 1) per row, seed = case number
% The optode positions, optical properties, mesh and link window are those recorded in the release; the plate gap is
% cfg.mesh_info.gap_reached, the window tolerance cfg.rules.selfcheck_tol and mu_eff cfg.rules.mu_eff.
if nargin < 2 || isempty(variant), variant = 'La'; end
if nargin < 3 || isempty(noise_level), noise_level = 0.01; end
meta = load(fullfile(work, 'dot_inputs.mat'), 'mode');
assert(strcmp(meta.mode, 'recompute'), 'run_dot_forward: use a fresh recompute work folder');
assert(~isfile(fullfile(work, ['forward_' variant '.mat'])) && ~isfolder(fullfile(work, ['nirfast_' variant])), ...
    'run_dot_forward: output already exists. Prepare a fresh work folder.');
G = load(fullfile(work, 'mesh.mat'), 'M', 'optics', 'cfg');
Lyt = load(fullfile(work, 'layouts.mat')); Lv = Lyt.L.(variant);
case_id = G.cfg.case_id;
A = jsondecode(fileread(fullfile(work, 'stepA.json')));
assert(~A.d_class, '%s is a D-class case (fewer measurable pairs than unknowns): no forward model', case_id);
assert(Lv.n_src > 0 && Lv.n_det > 0, '%s: layout %s has no optodes on a plate', case_id, variant);
gap = G.cfg.mesh_info.gap_reached; thr = G.cfg.rules.selfcheck_tol; mu_eff = G.cfg.rules.mu_eff;
t = tic;
R = s2g_forward_variant(G.M, G.optics, Lv.src, Lv.det, fullfile(work, ['nirfast_' variant]), [case_id '_' variant], []);
F = s2f_forward_pack(R, Lv, gap, thr, mu_eff);
save(fullfile(work, ['forward_' variant '.mat']), '-struct', 'F', '-v7');
N = s2f_noise(F.amp_het, case_id, noise_level);
save(fullfile(work, sprintf('noise_%s_%g.mat', variant, noise_level)), '-struct', 'N', '-v7');
fprintf('[run_dot_forward] %s %s: %d pairs (%d in the link window), %d sources, %d detectors, noise seed %d, %.1f s\n', ...
    case_id, variant, numel(F.amp_het), nnz(F.in_R100), size(Lv.src, 1), size(Lv.det, 1), N.seed, toc(t));
end

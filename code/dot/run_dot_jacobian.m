function [J, info] = run_dot_jacobian(work, out_file)
% RUN_DOT_JACOBIAN  Module 2: coarse-mesh CW Jacobian of ln(amplitude) with respect to mua for the kept measurement rows.
%   [J, info] = run_dot_jacobian(work)          % J [n_meas x n_coarse], double
%   run_dot_jacobian(work, 'J_coarse.mat')      % also saves J, kept_rows, P and the statistics (-v7.3; about 8 bytes x
%                                               % n_meas x n_coarse, e.g. 1.5 GB for DUKE_001)
% Inputs in work/: mesh.mat (fine nodes M.nodes, coarse mesh), select.mat (final variant, keep_rows) and
%   nirfast_<V>/<CASE>_<V>_hom.* (homogeneous NIRFAST model, written by run_dot_forward or copied from the release).
% Method (as in stage2_recon_s2g.m): every fine node is assigned to its nearest coarse node (P, sparse n_fine x n_coarse);
%   jacobian_stnd_cw_persource computes the forward and adjoint fields on the homogeneous fine mesh and projects with P.
%   Row order = kept rows in NIRFAST link order, the order of y in recon_all.mat. The reconstruction module recomputes J itself.
if nargin >= 2 && ~isempty(out_file)
    assert(~isfile(out_file) && ~isfolder(out_file), 'run_dot_jacobian: choose a new .mat file');
    [~, ~, ext] = fileparts(out_file);
    assert(strcmpi(ext, '.mat'), 'run_dot_jacobian: the output filename must end in .mat');
end
G = load(fullfile(work, 'mesh.mat'), 'M', 'coarse', 'cfg'); case_id = G.cfg.case_id;
Sel = load(fullfile(work, 'select.mat')); V = Sel.S.final_variant; keep = Sel.keep_rows(:);
assert(strcmp(Sel.S.status, 'OK') && strcmp(Sel.S.case_id, case_id), ...
    'run_dot_jacobian: selection must be valid and match the mesh case');
cn = G.coarse.nodes; nodes = G.M.nodes; n_c = size(cn, 1); n_f = size(nodes, 1);
nearest = knnsearch(cn, nodes); P = sparse(1:n_f, nearest, 1, n_f, n_c);
mh = load_mesh(fullfile(work, ['nirfast_' V], [case_id '_' V '_hom']));
[Jn, ~, Jst] = jacobian_stnd_cw_persource(mh, 0, P, keep); J = Jn.coarse; clear Jn mh
assert(size(J, 1) == nnz(keep) && size(J, 2) == n_c && all(isfinite(J(:))), 'run_dot_jacobian: unexpected size or non-finite values');
info = Jst; info.case_id = case_id; info.variant = V; info.n_meas = size(J, 1); info.n_coarse = n_c; info.n_fine = n_f;
fprintf('[run_dot_jacobian] %s %s: J [%d x %d], all finite, %.1f s\n', case_id, V, size(J, 1), n_c, Jst.t_total);
if nargin >= 2 && ~isempty(out_file)
    kept_rows = int32(find(keep)); stats = rmfield(Jst, 'probe');
    save(out_file, 'J', 'kept_rows', 'P', 'stats', '-v7.3');
    fprintf('[run_dot_jacobian] saved %s\n', out_file);
end
end

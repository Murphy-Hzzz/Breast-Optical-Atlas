function C = dot_compare_release(work, case_dir, recon_dir)
% DOT_COMPARE_RELEASE  Compare recomputed files with the released files of the same case (the release is only read).
%   C = dot_compare_release(work, 'Publish_data/Good/DUKE_001')               % recon_dir defaults to work/recon
%   C = dot_compare_release(work, case_dir, recon_dir)
% Use a folder created by dot_prepare_case. In published mode, skip the copied forward, noise and selection files.
% Compared when present in recompute mode: forward_La.mat (amplitudes, signed values, link, optode positions used), noise_La_0.01.mat (draws and
% noisy amplitudes), select.mat (keep_rows) and recon/recon_all.mat (y, and per method: lambda_L, kL, grid size, x_L, lambda_O,
% x_O; noisy Asave and, if both exist, noise-free Anf). Relative differences are max |a - b| / max |b| for data and
% ||a - b|| / ||b|| for solution vectors. Small differences at rounding level can come from a different MATLAB, NIRFAST mex
% or BLAS build or thread count.
if nargin < 3 || isempty(recon_dir), recon_dir = fullfile(work, 'recon'); end
pub = fullfile(case_dir, 'DOT_Recon');
meta = load(fullfile(work, 'dot_inputs.mat'), 'case_id', 'mode');
ref = load(fullfile(pub, 'mesh.mat'), 'cfg');
assert(strcmp(meta.case_id, ref.cfg.case_id), 'dot_compare_release: case IDs differ');
C = struct('case_id', meta.case_id, 'mode', meta.mode);
fresh = strcmp(meta.mode, 'recompute');
if ~fresh
    fprintf('[compare] Using released inputs. Skipping copied forward, noise and selection files.\n');
end
mrel = @(a, b) relative_error(a, b, Inf);
vrel = @(a, b) relative_error(a, b, 2);
f = fullfile(work, 'forward_La.mat');
if fresh && isfile(f)
    A = load(f); B = load(fullfile(pub, 'forward_La.mat'));
    C.forward = struct('amp_het_maxrel', mrel(A.amp_het, B.amp_het), 'amp_hom_maxrel', mrel(A.amp_hom, B.amp_hom), ...
        'sgn_het_maxrel', mrel(A.sgn_het, B.sgn_het), 'sgn_hom_maxrel', mrel(A.sgn_hom, B.sgn_hom), 'link_equal', isequal(A.link, B.link), ...
        'src_used_equal', isequal(A.src_used, B.src_used), 'det_used_equal', isequal(A.det_used, B.det_used));
    fprintf('[compare] forward: amp_het %.3g, amp_hom %.3g, sgn_het %.3g, sgn_hom %.3g (max rel diff); link equal %d; optode positions equal %d / %d\n', ...
        C.forward.amp_het_maxrel, C.forward.amp_hom_maxrel, C.forward.sgn_het_maxrel, C.forward.sgn_hom_maxrel, C.forward.link_equal, ...
        C.forward.src_used_equal, C.forward.det_used_equal);
end
f = fullfile(work, 'noise_La_0.01.mat');
if fresh && isfile(f)
    A = load(f); B = load(fullfile(pub, 'noise_La_0.01.mat'));
    C.noise = struct('e_equal', isequal(A.e, B.e), 'seed_equal', isequal(A.seed, B.seed), 'amp_het_noisy_maxrel', mrel(A.amp_het_noisy, B.amp_het_noisy));
    fprintf('[compare] noise: draws equal %d, seed equal %d, noisy amplitudes max rel diff %.3g\n', C.noise.e_equal, C.noise.seed_equal, C.noise.amp_het_noisy_maxrel);
end
f = fullfile(work, 'select.mat');
if fresh && isfile(f)
    A = load(f); B = load(fullfile(pub, 'select.mat'));
    C.select = struct('keep_rows_equal', isequal(A.keep_rows(:), B.keep_rows(:)), 'm', nnz(A.keep_rows), 'm_released', nnz(B.keep_rows));
    fprintf('[compare] selection: keep_rows equal %d (m %d, released %d)\n', C.select.keep_rows_equal, C.select.m, C.select.m_released);
end
f = fullfile(recon_dir, 'recon_all.mat');
if isfile(f)
    A = load(f, 'Asave', 'Anf', 'y', 'y0', 'kept_rows');
    B = load(fullfile(pub, 'recon', 'recon_all.mat'), 'Asave', 'Anf', 'y', 'y0', 'kept_rows');
    C.rows_equal = isequal(A.kept_rows(:), B.kept_rows(:));
    assert(C.rows_equal, 'dot_compare_release: retained channel indices or their order differ');
    C.y_maxrel = mrel(A.y, B.y);
    C.y0_maxrel = mrel(A.y0, B.y0);
    fprintf('[compare] %d rows, max relative differences: y %.3g, y0 %.3g\n', numel(A.y), C.y_maxrel, C.y0_maxrel);
    sets = {'Asave', 'noisy'; 'Anf', 'noise-free'};
    for s = 1:2
        na = numel(A.(sets{s, 1}));
        nb = numel(B.(sets{s, 1}));
        if s == 2 && (na == 0 || nb == 0)
            if na ~= nb
                fprintf('[compare] Noise-free results exist on one side only. Skipping this set.\n');
            end
            continue
        end
        assert(na == 5 && nb == 5, 'dot_compare_release: expected all five methods');
        for a = 1:5
            Ra = A.(sets{s, 1}){a}; Rb = B.(sets{s, 1}){a};
            assert(strcmp(Ra.key, Rb.key), 'dot_compare_release: method order differs at position %d', a);
            r = struct('data', sets{s, 2}, 'key', Rb.key, 'lam_L', Ra.lam_L, 'lam_L_released', Rb.lam_L, 'kL_equal', isequaln(Ra.kL, Rb.kL), ...
                'n_lams_equal', numel(Ra.lams) == numel(Rb.lams), 'x_L_rel', vrel(Ra.x_L, Rb.x_L), 'lam_O', Ra.lam_O, ...
                'lam_O_released', Rb.lam_O, 'x_O_rel', vrel(Ra.x_O, Rb.x_O));
            C.methods(s, a) = r;
            fprintf('[compare] %-10s %-6s lambda_L %.6g (released %.6g, index equal %d, grid size equal %d), x_L rel diff %.3g | lambda_O %.6g (released %.6g), x_O rel diff %.3g\n', ...
                r.data, r.key, r.lam_L, r.lam_L_released, r.kL_equal, r.n_lams_equal, r.x_L_rel, r.lam_O, r.lam_O_released, r.x_O_rel);
        end
    end
elseif ~fresh || ~isfield(C, 'forward')
    error('dot_compare_release: no recomputed outputs found');
end
end

function r = relative_error(a, b, p)
assert(numel(a) == numel(b), 'dot_compare_release: arrays have different lengths');
a = double(a(:));
b = double(b(:));
if any(~isfinite(a)) || any(~isfinite(b))
    r = NaN;
    return
end
den = norm(b, p);
if den == 0
    if all(a == b), r = 0; else, r = Inf; end
else
    r = norm(a - b, p) / den;
end
end

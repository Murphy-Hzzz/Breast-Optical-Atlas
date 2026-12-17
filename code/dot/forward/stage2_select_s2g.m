function stage2_select_s2g(c, d, T, lv, tier)
% STAGE2_SELECT_S2G  Channel selection of one case: defences (b), (c), (d) on the La forward data, with the rescue ladder used
% when fewer measurements than unknowns remain. Called by run_dot_select.m. Writes d/select.mat (S, keep_rows), d/select.json.
%   c  : case id (e.g. 'DUKE_001');  d : work folder with stepA.json, mesh.mat, layouts.mat, forward_La.mat (the noise file
%        noise_La_<lv>.mat is read, or created with s2f_noise.m if absent)
%   T  : negative-node fraction threshold T_NEG (0.25281478322759271 in all released cases);  lv : noise level (0.01)
%   tier: compression tier (record only)
% Defences:
%  (b) a source not moved into the mesh by NIRFAST load_mesh of the homogeneous model (move <= 1e-6 mm) is removed with all its rows;
%  (c) a source whose forward field, or a detector whose adjoint field, has a negative-node fraction > T (het or hom model,
%      whichever is larger) is removed with all its rows;
%  (d) a row enters the reconstruction only if it is in the link window and sgn_het > 0, sgn_hom > 0 (signed boundary
%      values), noisy amp_het > 0, amp_hom >= floor and noisy amp_het >= floor (floor = 1e-12 * max A_hom).
%  m = rows left, n = coarse nodes (unknowns). m >= n -> done (variant La). Otherwise:
%  R1: every (b)-removed source is moved with s2f_move_rule(..., 'r1') on the homogeneous La mesh; recovered sources are added
%      back with fixed positions (variant La_R1); new forward + noise, then (c)(d) again -> m_R1.
%  R2: variant L0 (layout without the edge exclusion (a)) -> forward (if not already run) + noise -> (b)(c)(d) -> m_R2.
%  R3: still m < n -> no reconstruction (poor_reason layout_insufficient_after_rescue).
% The rescue ladder was not needed in any released case (select.json rescue_path 'none').
assert(~isnan(T), 'T_NEG not set');
t0 = tic;
fprintf('=== stage2_select_s2g %s (%s) T_NEG %.6g noise %g tier %s ===\n', c, datestr(now, 'yyyy-mm-dd HH:MM:SS'), T, lv, tier);
A = jsondecode(fileread(fullfile(d, 'stepA.json')));
S = struct('case_id', c, 'T_NEG', T, 'noise_level', lv, 'tier', tier, 'generated', datestr(now, 31), 'steps', struct([]));
if A.d_class
    S.status = 'POOR_D_CLASS'; S.final_variant = ''; S.m_final = 0; S.n_unknowns = A.n_coarse; S.m0 = A.m0_R100;
    save_out(d, S, []); fprintf('[select] %s D class before the defences (m0 %d < n %d)\nSELECT_DONE %s\n', c, A.m0_R100, A.n_coarse, c); return
end
G = load(fullfile(d, 'mesh.mat')); Lyt = load(fullfile(d, 'layouts.mat')); L = Lyt.L;
n = size(G.coarse.nodes, 1); gap = G.cfg.mesh_info.gap_reached; thr = G.cfg.rules.selfcheck_tol; mu_eff = G.cfg.rules.mu_eff;
S.n_unknowns = n; S.m0 = A.m0_R100; S.scheme = A.scheme;
% ---------------- La ----------------
[F, N] = load_variant(d, c, 'La', lv);
if isempty(F)
    Da = empty_defence('La', 'NO_OPTODES after (a)'); keepA = [];
else
    [Da, keepA] = defences(F, N, T, 'La', true);
end
Da.a_removed_src = L.L0.n_src - L.La.n_src; Da.a_removed_det = L.L0.n_det - L.La.n_det;     % (a) relative to the L0 layout
Da.a_candidates_lo = L.La.info.n_candidates_lo; Da.a_candidates_hi = L.La.info.n_candidates_hi;
Da.a_plate_nodes_lo = L.La.info.n_plate_nodes_lo; Da.a_plate_nodes_hi = L.La.info.n_plate_nodes_hi;
S.steps = Da; final = 'La'; keep = keepA; path_taken = 'none';
force = strcmp(getenv('S2G_TEST_FORCE_RESCUE'), '1');          % test switch only (never set in production runs; logged)
if force, fprintf(2, '[select] TEST MODE: rescue ladder forced\n'); S.test_force_rescue = true; end
if Da.m_final < n || force
    path_taken = 'R1';
    % ---------------- R1 ----------------
    D1 = empty_defence('La_R1', ''); keep1 = [];
    unm = [];
    if ~isempty(F), unm = find(~moved_hom(F)); end
    D1.r1_unmoved = numel(unm); D1.r1_recovered = 0;
    if ~isempty(unm)
        vd = fullfile(d, 'nirfast_La'); mo = load_mesh(fullfile(vd, [c '_La_hom']));
        sd_o = 1 / mean(mo.mus); po = F.src_used_hom; ok = false(numel(unm), 1); chk = false(numel(unm), 1);
        for k = 1:numel(unm)
            x = F.src_written(unm(k), :);
            [~, i0] = s2f_move_rule(mo, x, 'nirfast', sd_o); chk(k) = ~i0.moved;                 % replica agrees: not moved
            [p2, i2] = s2f_move_rule(mo, x, 'r1', sd_o);                                          % homogeneous mesh only
            if i2.moved, ok(k) = true; po(unm(k), :) = p2; end
        end
        clear mo
        D1.r1_recovered = nnz(ok); D1.r1_replica_agrees_unmoved = all(chk);
        if any(ok)
            keepsrc = true(size(F.src_written, 1), 1); keepsrc(unm(~ok)) = false;
            Lv = subset_layout(L.La, keepsrc);
            R = s2g_forward_variant(G.M, G.optics, Lv.src, Lv.det, fullfile(d, 'nirfast_La_R1'), [c '_La_R1'], po(keepsrc, :));
            F1 = s2f_forward_pack(R, Lv, gap, thr, mu_eff); F1.r1_recovered_src = find(ismember(find(keepsrc), unm(ok)));
            save(fullfile(d, 'forward_La_R1.mat'), '-struct', 'F1', '-v7');
            N1 = s2f_noise(F1.amp_het, c, lv); save(fullfile(d, sprintf('noise_La_R1_%g.mat', lv)), '-struct', 'N1', '-v7');
            [D1b, keep1] = defences(F1, N1, T, 'La_R1', false);
            D1 = merge_struct(D1b, D1);
        end
    end
    S.steps(end+1) = fill_like(D1, S.steps(1));
    if ~isempty(keep1) && D1.m_final >= n && ~force
        final = 'La_R1'; keep = keep1;
    else
        path_taken = 'R2';
        % ---------------- R2 ----------------
        if ~exist(fullfile(d, 'forward_L0.mat'), 'file')
            R = s2g_forward_variant(G.M, G.optics, L.L0.src, L.L0.det, fullfile(d, 'nirfast_L0'), [c '_L0'], []);
            F0 = s2f_forward_pack(R, L.L0, gap, thr, mu_eff); save(fullfile(d, 'forward_L0.mat'), '-struct', 'F0', '-v7');
        end
        [F0, N0] = load_variant(d, c, 'L0', lv);
        [D2, keep2] = defences(F0, N0, T, 'L0 (R2)', true);
        S.steps(end+1) = fill_like(D2, S.steps(1));
        if D2.m_final >= n
            final = 'L0'; keep = keep2;
        else
            path_taken = 'R3'; final = ''; keep = [];
        end
    end
end
S.rescue_path = path_taken; S.final_variant = final;
if isempty(final)
    S.status = 'POOR_AFTER_RESCUE'; S.poor_reason = 'layout_insufficient_after_rescue'; S.m_final = S.steps(end).m_final;
else
    S.status = 'OK'; S.poor_reason = ''; S.m_final = nnz(keep);
end
S.m_over_n = S.m_final / n; S.t_s = toc(t0);
save_out(d, S, keep);
fprintf('[select] %s: La m %d / n %d -> path %s -> final %s m %d (m/n %.2f) | (b) src %d, (c) src %d det %d, (d) rows %d | %.1fs\nSELECT_DONE %s\n', ...
    c, Da.m_final, n, path_taken, final, S.m_final, S.m_over_n, Da.b_removed_src, Da.c_removed_src, Da.c_removed_det, Da.d_removed_rows, S.t_s, c);

end

% ======================================================================================
function [F, N] = load_variant(d, c, V, lv)
    fn = fullfile(d, ['forward_' V '.mat']);
    if ~exist(fn, 'file'), F = []; N = []; return; end
    F = load(fn);
    nf = fullfile(d, sprintf('noise_%s_%g.mat', V, lv));
    if exist(nf, 'file'), N = load(nf); else, N = s2f_noise(F.amp_het, c, lv); save(nf, '-struct', 'N', '-v7'); end
    assert(N.n == numel(F.amp_het) && N.level == lv);
end
function [D, keep] = defences(F, N, T, V, apply_b)
    ls = F.link(:, 1); ld = F.link(:, 2); ns = size(F.src_written, 1); nd = size(F.det_written, 1);
    sb = true(ns, 1); if apply_b, sb = moved_hom(F); end
    sc = sb & F.neg_src(:) <= T; dc = F.neg_det(:) <= T;
    base = F.in_R100(:);
    rb = base & sb(ls); rc = rb & sc(ls) & dc(ld);
    dok = F.sgn_het(:) > 0 & F.sgn_hom(:) > 0 & N.amp_het_noisy(:) > 0 & isfinite(N.amp_het_noisy(:)) & F.amp_hom(:) >= F.floor_value & N.amp_het_noisy(:) >= F.floor_value;
    keep = rc & dok;
    D = struct('variant', V, 'note', '', 'n_src', ns, 'n_det', nd, 'rows_R100', nnz(base), ...
        'b_removed_src', nnz(~sb), 'b_removed_rows', nnz(base) - nnz(rb), ...
        'c_removed_src', nnz(sb & ~sc), 'c_removed_det', nnz(~dc), 'c_removed_rows', nnz(rb) - nnz(rc), ...
        'd_removed_rows', nnz(rc) - nnz(keep), 'd_sgn_nonpos_rows', nnz(rc & ~(F.sgn_het(:) > 0 & F.sgn_hom(:) > 0)), 'd_below_floor_rows', nnz(rc & (F.amp_hom(:) < F.floor_value | N.amp_het_noisy(:) < F.floor_value)), ...
        'm_final', nnz(keep), 'src_kept', nnz(sc), 'det_kept', nnz(dc), ...
        'removed_src_idx', find(~sc)', 'removed_src_reason', {reason_src(sb, sc)}, 'removed_src_dfree', F.dfree_src(~sc)', 'removed_src_q', F.src_q(~sc)', ...
        'removed_src_neg', F.neg_src(~sc)', 'removed_det_idx', find(~dc)', 'removed_det_dfree', F.dfree_det(~dc)', 'removed_det_q', F.det_q(~dc)', 'removed_det_neg', F.neg_det(~dc)', ...
        'kept_src_neg_max', max([F.neg_src(sc); 0]), 'kept_det_neg_max', max([F.neg_det(dc); 0]), ...
        'r1_unmoved', NaN, 'r1_recovered', NaN, 'r1_replica_agrees_unmoved', NaN, 'a_removed_src', NaN, 'a_removed_det', NaN, ...
        'a_candidates_lo', NaN, 'a_candidates_hi', NaN, 'a_plate_nodes_lo', NaN, 'a_plate_nodes_hi', NaN);
end
function m = moved_hom(F)
    % defence (b): the hom load decides; the het model uses the same positions (asserted in s2g_forward_variant:
    % positions_identical)
    assert(isfield(F, 'positions_identical') && F.positions_identical, 'S2G: forward file without identical het / hom positions');
    m = sqrt(sum((F.src_used_hom - F.src_written).^2, 2)) > 1e-6;
end
function r = reason_src(sb, sc)
    r = repmat({''}, 1, nnz(~sc)); idx = find(~sc);
    for k = 1:numel(idx), if ~sb(idx(k)), r{k} = 'b'; else, r{k} = 'c'; end, end
end
function D = empty_defence(V, note)
    D = struct('variant', V, 'note', note, 'n_src', 0, 'n_det', 0, 'rows_R100', 0, 'b_removed_src', 0, 'b_removed_rows', 0, 'c_removed_src', 0, 'c_removed_det', 0, ...
        'c_removed_rows', 0, 'd_removed_rows', 0, 'd_sgn_nonpos_rows', 0, 'd_below_floor_rows', 0, 'm_final', 0, 'src_kept', 0, 'det_kept', 0, ...
        'removed_src_idx', [], 'removed_src_reason', {{}}, 'removed_src_dfree', [], 'removed_src_q', [], 'removed_src_neg', [], 'removed_det_idx', [], 'removed_det_dfree', [], ...
        'removed_det_q', [], 'removed_det_neg', [], 'kept_src_neg_max', NaN, 'kept_det_neg_max', NaN, 'r1_unmoved', NaN, 'r1_recovered', NaN, 'r1_replica_agrees_unmoved', NaN, ...
        'a_removed_src', NaN, 'a_removed_det', NaN, 'a_candidates_lo', NaN, 'a_candidates_hi', NaN, 'a_plate_nodes_lo', NaN, 'a_plate_nodes_hi', NaN);
end
function A = merge_struct(A, B)
    for f = fieldnames(B)', if ~isfield(A, f{1}) || (isnumeric(A.(f{1})) && isscalar(A.(f{1})) && isnan(A.(f{1}))), A.(f{1}) = B.(f{1}); end, end
end
function B = fill_like(A, ref)
    B = ref; for f = fieldnames(ref)', if isfield(A, f{1}), B.(f{1}) = A.(f{1}); end, end
end
function Lv = subset_layout(Lx, keepsrc)
    Lv = Lx; Lv.src = Lx.src(keepsrc, :); Lv.n_src = nnz(keepsrc);
    for k = {'src_pass', 'src_node_id', 'dfree_src'}, if ~isempty(Lx.(k{1})), Lv.(k{1}) = Lx.(k{1})(keepsrc); end, end
end
function save_out(d, S, keep)
    keep_rows = logical(keep); %#ok<NASGU>
    save(fullfile(d, 'select.mat'), 'S', 'keep_rows', '-v7');
    fid = fopen(fullfile(d, 'select.json'), 'w'); fprintf(fid, '%s', jsonencode(S, 'PrettyPrint', true)); fclose(fid);
end

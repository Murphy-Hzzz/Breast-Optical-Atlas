function stage2_recon_s2g(case_id, d, rdir, lv, nf_also, tier)
% STAGE2_RECON_S2G  DOT reconstruction of one case: coarse-mesh Jacobian, five regularised reconstructions with L-curve
% selection, and the evaluation criteria c1-c8. Called by run_dot_recon.m.
%   case_id : case id, e.g. 'DUKE_001'
%   d       : work folder with mesh.mat, layouts.mat, select.mat, forward_<V>.mat, noise_<V>_<lv>.mat and nirfast_<V>/
%             (<V> = select.mat S.final_variant; 'La' in all released cases)
%   rdir    : output folder: recon_all.mat, recon_summary.json, summary_rows.csv (as released) and branch_record.json
%             (first-pass indices and extension decision of every lambda search)
%   lv      : noise level of the noisy data file (0.01)
%   nf_also : true -> every sweep is repeated on the noise-free data y0 (selected solutions and criteria kept in Anf)
%   tier    : compression tier written into summary_rows.csv (record only)
% Method (dataset PROVENANCE.md section 4 and data_dictionary.md section 5):
%  - rows: the measurement rows kept by the channel selection (select.mat keep_rows); y = ln(noisy A_het / A_hom); the noise-free
%    y0 = ln(A_het / A_hom) of the same rows.
%  - Jacobian: jacobian_stnd_cw_persource on the homogeneous NIRFAST mesh; the columns of the fine nodes are summed onto the
%    nearest coarse node (P).
%  - Standard, sensitivity-weighted and Soft-Prior Tikhonov: lambda grid logspace(-6, 6, 50).
%  - Tikhonov + non-negativity: fista_nonneg_batch (certified ||x - x*|| <= 1e-3 ||x||, cap 100000 iterations) on
%    lam = lambda_max(H) * 10.^(-11:0.25:0); upward extension only (the lower end is the numerical floor of the stopping rule).
%  - TV: ADMM run to convergence along the lambda path (settings in s2g_tv_params.m); grid logspace(-5, 3, 30).
%  - lambda_L: L-curve corner (largest positive signed Menger curvature among interior grid points, 2 dropped at each end).
%    Tikhonov methods: lambda_L at the boundary of the allowed points extends the grid once by 4 decades in that direction
%    (upward only for non-negative Tikhonov). TV: a boundary corner or no positive curvature extends the grid (both ends if
%    none); still no interior corner -> lambda_L undefined (tv_no_corner).
%  - lambda_O: the lambda with the highest correlation with the coarse reference contrast (dmua_true_c), comparison only. It
%    never triggers or steers an extension of the lambda_L grid; extra TV points for lambda_O are evaluation only.
%  - Soft-Prior uses the MRI tumour / vessel labels as a prior: an MRI-guided reference, not pure DOT.
if ~exist(rdir, 'dir'), mkdir(rdir); end
fprintf('=== stage2_recon_s2g %s (%s) noise %g noisefree_also %d ===\n', case_id, datestr(now, 'yyyy-mm-dd HH:MM:SS'), lv, nf_also);
T = struct(); t_all = tic;
Sel = load(fullfile(d, 'select.mat')); S = Sel.S; keep = Sel.keep_rows(:);
assert(strcmp(S.status, 'OK'), 'step B status is %s: no reconstruction', S.status);
V = S.final_variant;
G = load(fullfile(d, 'mesh.mat')); Lyt = load(fullfile(d, 'layouts.mat'));
F = load(fullfile(d, ['forward_' V '.mat'])); N = load(fullfile(d, sprintf('noise_%s_%g.mat', V, lv)));
LV = Lyt.L.(strrep(V, '_R1', ''));
assert(numel(keep) == numel(F.amp_het));
gap = G.cfg.mesh_info.gap_reached; plate_lo = G.cfg.mesh_info.plate_lo; plate_hi = G.cfg.mesh_info.plate_hi; mua_bg = G.optics.mua_bg;
tc = G.tumor_centroid_mm; sp = G.cfg.mesh_info.spacing(:)'; out_lo = G.cfg.mesh_info.out_lo(:)';
cn = G.coarse.nodes; ce = double(G.coarse.elements); cvol = G.coarse.tet_vol; nodes = G.M.nodes; n_c = size(cn, 1); n_f = size(nodes, 1);
% ---- Jacobian (all kept rows) ----
t = tic;
nearest = knnsearch(cn, nodes); P = sparse(1:n_f, nearest, 1, n_f, n_c);
mh = load_mesh(fullfile(d, ['nirfast_' V], [case_id '_' V '_hom']));
[Jn, ~, Jst] = jacobian_stnd_cw_persource(mh, 0, P, keep); J = Jn.coarse; clear Jn mh
Jst.t_total = toc(t); T.jacobian = Jst.t_total;
y = log(N.amp_het_noisy(keep) ./ F.amp_hom(keep)); y0 = log(F.amp_het(keep) ./ F.amp_hom(keep)); n_meas = numel(y);
assert(size(J, 1) == n_meas && size(J, 2) == n_c && all(isfinite(y)) && all(isfinite(J(:))));
fprintf('[s2g-recon] %s variant %s: J [%d x %d] in %.1fs (fields %.1f, B %.1f, mult %.1f); y noisy vs noise-free: rms diff %.4f\n', case_id, V, n_meas, n_c, Jst.t_total, Jst.t_fields, Jst.t_assembly_B, Jst.t_multiply, sqrt(mean((y - y0).^2)));
colc = full(sum(P, 1))'; colc(colc == 0) = 1;
truth = (P' * (G.optics.node_mua - mua_bg)) ./ colc; vessel_c = (P' * G.optics.node_vessel_frac) ./ colc; tumor_c = (P' * G.optics.node_tumor_frac) ./ colc;
Vn = accumarray(ce(:), repmat(cvol / 4, 4, 1), [n_c 1]);
u = min(cn(:,1) - plate_lo, plate_hi - cn(:,1)) / (gap/2); u = max(min(u, 1), 0);
% ---- H, g, ||y||^2 once ----
t = tic; H = J' * J; g = J' * y; yy = y' * y; g0 = J' * y0; yy0 = y0' * y0; T.H = toc(t);
Hd = diag(H); lam_max = eigs(H, 1); T.eigs = toc(t) - T.H;
fprintf('[s2g-recon] meas %d, coarse %d, fine %d, meas/unk %.2f; lambda_max(H) %.3e; truth max %.4f\n', n_meas, n_c, n_f, n_meas/n_c, lam_max, max(truth));
I = eye(n_c);
w_sens = Hd + 0.01 * max(Hd);
w_sp = ones(n_c, 1); is_t = tumor_c > 0.1; is_v = vessel_c > 0.1 & ~is_t; w_sp(is_t) = 0.01; w_sp(is_v) = 0.1;
for i = 1:n_c, tf = tumor_c(i); vf = vessel_c(i); if tf > 0 || vf > 0, w_sp(i) = max(0.01, 1.0 - 0.99*tf - 0.9*vf); end, end
edges = [ce(:,[1 2]); ce(:,[1 3]); ce(:,[1 4]); ce(:,[2 3]); ce(:,[2 4]); ce(:,[3 4])]; edges = unique(sort(edges, 2), 'rows'); n_edges = size(edges, 1);
Dm = sparse([1:n_edges, 1:n_edges], [edges(:,1); edges(:,2)], [ones(n_edges,1); -ones(n_edges,1)], n_edges, n_c);
DtD = Dm' * Dm; DtDf = full(DtD); rho_admm = 1.0 * norm(H, 'fro') / norm(DtDf, 'fro');   % rho0
TV = s2g_tv_params();                                                                    % TV ADMM settings
NN = struct('delta', 1e-3, 'cap', 100000, 'check_every', 10, 'rel_grid', -11:0.25:0, 'ext_up_decades', 4);
alg = struct('name', {'Standard Tikhonov', 'Tikhonov + nonneg', 'Sensitivity-weighted Tikhonov', 'TV (ADMM)', 'Soft-Prior (MRI-guided reference)'}, ...
             'key', {'tik', 'tiknn', 'sens', 'tv', 'sp'}, 'pure_dot', {true, true, true, true, false}, 'nonneg', {false, true, false, false, false}, ...
             'regname', {'||x||', '||x||', '||Lx||', '||Dx||_1', '||Lx||'}, 'lam_lo', {-6, NaN, -6, -5, -6}, 'lam_hi', {6, NaN, 6, 3, 6}, 'n_lam', {50, 45, 50, 30, 50});
regfuns = {@(x) norm(x), @(x) norm(x), @(x) sqrt(sum(w_sens .* x.^2)), @(x) sum(abs(Dm * x)), @(x) norm(w_sp .* x)};
rng(42); permidx = zeros(n_c, 1000); for p = 1:1000, permidx(:, p) = randperm(n_c)'; end
crit_cols = {'c1_no_nan_inf','c2_rel_residual','c3_mag_ratio','c4_corr_vessel','c4_perm_z','c5_surface','c5_mid','c5_deep','c5_surface_dominated','c6_corr_truth','c6_corr_tumor','c7_peak_dist_mm','c7_poscentroid_dist_mm','c8_neg_frac'};
datasets = {'noisy'}; if nf_also, datasets{end+1} = 'noisefree'; end
ALL = struct();
for ds = datasets
    if strcmp(ds{1}, 'noisy'), gg = g; yv = y; yyv = yy; else, gg = g0; yv = y0; yyv = yy0; end
    solvers = {@(lam) (H + lam * I) \ gg, [], @(lam) (H + lam * diag(w_sens)) \ gg, @(ls, init) tv_path(ls, H, gg, Dm, DtDf, rho_admm, TV, init), @(lam) (H + lam * diag(w_sp.^2)) \ gg};
    A = cell(1, 5);
    for a = 1:5
        ta = tic;
        switch alg(a).key
            case 'tiknn', R = nonneg_sweep(H, gg, yyv, truth, lam_max, NN, regfuns{a});
            case 'tv',    R = tv_sweep(solvers{a}, regfuns{a}, logspace(alg(a).lam_lo, alg(a).lam_hi, alg(a).n_lam), H, gg, yyv, truth);
            otherwise,    R = std_sweep(solvers{a}, regfuns{a}, logspace(alg(a).lam_lo, alg(a).lam_hi, alg(a).n_lam), H, gg, yyv, truth, alg(a).key);
        end
        R.t_sweep_s = toc(ta); R.name = alg(a).name; R.key = alg(a).key; R.pure_dot = alg(a).pure_dot; R.nonneg = alg(a).nonneg; R.regname = alg(a).regname;
        if isnan(R.lam_L), R.crit_L = nan_criteria(crit_cols); else, R.crit_L = criteria(R.x_L, R.lam_L, J, yv, truth, vessel_c, tumor_c, u, Vn, cn, tc, permidx, alg(a).nonneg); end
        R.crit_O = criteria(R.x_O, R.lam_O, J, yv, truth, vessel_c, tumor_c, u, Vn, cn, tc, permidx, alg(a).nonneg);
        R.crit_L.idx = R.kL; R.crit_O.idx = R.kO;
        C = R.crit_L;
        fprintf('[s2g-recon][%s][%s][L lam %.2e idx %g/%d%s] c1 %d | c2 %.4f | c3 %.3f | c4 %.3f z %.1f | c5 %.2f/%.2f/%.2f | c6 %.3f / %.3f | c7 %.1f / %.1f mm | c8 %.3f | %.1fs%s\n', ...
            ds{1}, alg(a).key, R.lam_L, R.kL, numel(R.lams), repmat(' NO CORNER', 1, isnan(R.lam_L)), C.c1_no_nan_inf, C.c2_rel_residual, C.c3_mag_ratio, C.c4_corr_vessel, C.c4_perm_z, ...
            C.c5_surface, C.c5_mid, C.c5_deep, C.c6_corr_truth, C.c6_corr_tumor, C.c7_peak_dist_mm, C.c7_poscentroid_dist_mm, C.c8_neg_frac, R.t_sweep_s, ext_note(R));
        fp = R.first_pass_rec;                                                           % per-branch record of the lambda search
        fprintf('[s2g-recon][branch][%s][%s] first pass kL %g kO %g of %d (L at end %d, O at end %d); extension "%s" (%s); final kL %g kO %g of %d; still_at_end_L %d still_at_end_O %d\n', ...
            ds{1}, alg(a).key, fp.kL, fp.kO, fp.n, fp.end_L, fp.end_O, R.extend_dir, fp.reason, R.kL, R.kO, numel(R.lams), R.still_at_end_L, R.still_at_end_O);
        A{a} = R;
    end
    ALL.(ds{1}) = A;
end
A = ALL.noisy; T.algorithms = sum(cellfun(@(r) r.t_sweep_s, A));
% ---- summary rows ----
fid = fopen(fullfile(rdir, 'summary_rows.csv'), 'w');
fprintf(fid, 'case_id,tier,data,algorithm,key,pure_dot,which,lambda,lambda_idx,n_lambda,grid_extended,extend_dir,at_grid_end,tv_no_corner,nonneg_all_converged,nonneg_n_cap_hit,nonneg_iters_max,nonneg_cert_max,tv_all_converged,tv_n_cap_hit,tv_iters_max,tv_iters_total,tv_n_lams,tv_n_dual_floor_active,tv_n_rho_floored,%s,lambda_L_over_O,t_sweep_s,t_jacobian_s,n_meas,n_coarse,n_fine,n_src,n_det,gap_mm,final_variant,rescue_path,lambda_max_H\n', strjoin(crit_cols, ','));
for ds = datasets
    AA = ALL.(ds{1});
    for a = 1:5
        R = AA{a};
        for w = {'L', 'O'}
            C = R.(['crit_' w{1}]); if strcmp(w{1}, 'L'), ae = R.still_at_end_L; else, ae = R.still_at_end_O; end
            vals = cellfun(@(k) sprintf('%.6g', double(C.(k))), crit_cols, 'UniformOutput', false);
            fprintf(fid, '%s,%s,%s,%s,%s,%d,%s,%.6g,%g,%d,%d,%s,%d,%d,%d,%d,%d,%.3g,%d,%d,%d,%d,%d,%d,%d,%s,%.6g,%.1f,%.1f,%d,%d,%d,%d,%d,%.3f,%s,%s,%.6g\n', case_id, tier, ds{1}, R.name, R.key, R.pure_dot, w{1}, C.lambda, C.idx, numel(R.lams), R.extended, R.extend_dir, ae, ...
                R.tv_no_corner, R.nn_all_converged, R.nn_cap_hit, R.nn_iters_max, R.nn_cert_max, R.tv_all_converged, R.tv_n_cap_hit, R.tv_iters_max, R.tv_iters_total, R.tv_n_lams, R.tv_n_floor_active, R.tv_n_rho_floored, strjoin(vals, ','), R.lam_L / R.lam_O, R.t_sweep_s, Jst.t_total, n_meas, n_c, n_f, ...
                numel(unique(F.link(keep, 1))), numel(unique(F.link(keep, 2))), gap, V, S.rescue_path, lam_max);
        end
    end
end
fclose(fid);
res = struct('case_id', case_id, 'final_variant', V, 'rescue_path', S.rescue_path, 'n_meas', n_meas, 'n_coarse', n_c, 'n_fine', n_f, 'meas_per_unknown', n_meas/n_c, ...
    'noise_level', lv, 'noise_seed', N.seed, 'rho_admm', rho_admm, 'tv', TV, 'nonneg', NN, 'lambda_max_H', lam_max, 'n_edges', n_edges, ...
    'timings_s', T, 'jacobian_stats', rmfield(Jst, 'probe'), 'oracle_note', 'oracle lambda uses ground truth; comparison only', ...
    'softprior_note', 'Soft-Prior uses the MRI tumour/vessel labels as prior: MRI-guided reference, NOT pure DOT', 'generated', datestr(now, 31));
BR = {};                                                                                 % per-branch record (branch_record.json)
for ds = datasets
    for a = 1:5
        R = ALL.(ds{1}){a}; br = R.first_pass_rec; br.data = ds{1}; br.key = R.key; br.final_n = numel(R.lams); br.final_lam_lo = R.lams(1);
        br.final_lam_hi = R.lams(end); br.final_kL = R.kL; br.final_kO = R.kO; br.lambda_L = R.lam_L; br.lambda_O = R.lam_O; br.extended = R.extended;
        br.extend_dir = R.extend_dir; br.still_at_end_L = R.still_at_end_L; br.still_at_end_O = R.still_at_end_O; br.tv_no_corner = R.tv_no_corner; BR{end+1} = br; %#ok<SAGROW>
    end
end
fid = fopen(fullfile(rdir, 'branch_record.json'), 'w'); fprintf(fid, '%s', jsonencode(BR, 'PrettyPrint', true)); fclose(fid);
Asave = A; for a = 1:5, Asave{a}.X = single(Asave{a}.X); if isfield(Asave{a}, 'first_pass'), Asave{a}.first_pass = []; end, Asave{a} = rmfield(Asave{a}, 'first_pass_rec'); end
rel_depth = u; node_vol = Vn; coarse_nodes = cn; coarse_elements = int32(ce); dmua_true_c = truth; kept_rows = int32(find(keep));
if nf_also, Anf = ALL.noisefree; for a = 1:5, Anf{a}.X = []; Anf{a} = rmfield(Anf{a}, 'first_pass_rec'); end, else, Anf = {}; end
save(fullfile(rdir, 'recon_all.mat'), 'Asave', 'Anf', 'dmua_true_c', 'vessel_c', 'tumor_c', 'coarse_nodes', 'coarse_elements', 'rel_depth', 'node_vol', 'kept_rows', 'y', 'y0', 'w_sens', 'w_sp', 'res', '-v7.3');
resj = res; resj.criteria = struct();
for ds = datasets
    for a = 1:5
        R = ALL.(ds{1}){a};
        resj.criteria.([ds{1} '_' R.key]) = struct('name', R.name, 'lambda_L', R.lam_L, 'lambda_O', R.lam_O, 'extended', R.extended, 'tv_no_corner', R.tv_no_corner, ...
            'nonneg_all_converged', R.nn_all_converged, 'nonneg_n_cap_hit', R.nn_cap_hit, 'tv_all_converged', R.tv_all_converged, 'tv_n_cap_hit', R.tv_n_cap_hit, 'tv_iters_max', R.tv_iters_max, 'crit_L', R.crit_L, 'crit_O', R.crit_O, 't_sweep_s', R.t_sweep_s);
    end
end
fid = fopen(fullfile(rdir, 'recon_summary.json'), 'w'); fprintf(fid, '%s', jsonencode(resj, 'PrettyPrint', true)); fclose(fid);
fprintf('[s2g-recon] algorithms done in %.1fs (H %.1fs); saved recon_all.mat\n', T.algorithms, T.H);
fprintf('[s2g-recon] total %.1fs\nRECON_DONE %s\n', toc(t_all), case_id);

end

%% ======================= local functions =======================
function s = ext_note(R)
    s = ''; if R.extended, s = sprintf(' [extended %s]', R.extend_dir); end
    if R.still_at_end_L, s = [s ' [lambda_L at grid end]']; end
    if R.tv_no_corner, s = [s ' [TV: no corner]']; end
    if ~isnan(R.nn_all_converged) && ~R.nn_all_converged, s = [s sprintf(' [nonneg: %d lambdas NOT converged]', R.nn_cap_hit)]; end
    if ~isnan(R.tv_all_converged), s = [s sprintf(' [TV ADMM: %d lambdas, %d NOT converged, max %d it]', R.tv_n_lams, R.tv_n_cap_hit, R.tv_iters_max)]; end
end
function [X, info] = tv_path(lams, H, g, Dm, Lf, rho0, TV, init)
    % TV ADMM run to convergence for every lambda of lams, processed from large to small (warm start: x, z and the
    % unscaled dual y = rho*u are carried from the previous, larger lambda; init = state to continue from, [] = zeros and c = c0).
    % Penalty (path-balanced): rho_k = max(c_k * rho0 * lambda_k / lam_ref, rho_floor_rel * rho0); after lambda_k,
    % c_{k+1} = clip(c_k * clip(sqrt(q_k), 1/c_step, c_step), c_min, c_max) with q_k = (||r||/eps_pri) / (||s||/eps_dual) at the stop
    % (the residual that stopped last shows which side rho is on). If the solution
    % of lambda_k is completely flat (final z = 0: every edge difference shrunk to zero; then s = 0 and q carries no information
    % about rho), c is NOT changed (TV.hold_c_if_flat; recorded per lambda as c_held). One inverse of (H + rho_k D'D) per lambda.
    % Stop when ||r|| <= eps_pri and ||s|| <= eps_dual (r = Dx - z; s = rho D'(z - z_prev) = -(Hx - g + D'y), the stationarity
    % residual of the x-subproblem); eps_pri = sqrt(p) eps_abs + eps_rel max(||Dx||, ||z||); eps_dual = eps_rel ||D'y||, plus
    % dual_abs_rel ||g|| for lambda < dual_floor_below (points of a downward-extended grid only: there the textbook tolerance can
    % fall below what double precision can reach once rho is at its floor; recorded per lambda whether the floor dominated);
    % or at TV.cap iterations (converged = false).
    % Output X and info in the order of lams.
    [ls, ord] = sort(lams(:)', 'descend');
    n = size(H, 1); p = size(Dm, 1); Dt = Dm'; K = numel(ls); ng = norm(g);
    assert(strcmp(TV.dual_scale, 'Dty_plus_abs_g'), 'S2G: unknown TV dual scale');
    if nargin < 8 || isempty(init), x = zeros(n, 1); z = zeros(p, 1); y = z; c = TV.c0; else, x = init.x; z = init.z; y = init.y; c = init.c; end %#ok<NASGU>
    Xs = zeros(n, K); itk = zeros(1, K); cvk = false(1, K); rhok = zeros(1, K); ck = zeros(1, K); rk = zeros(1, K); sk = rk; tk = rk; qk = rk; flk = false(1, K); fak = false(1, K); hk = false(1, K);
    for k = 1:K
        t0 = tic; lam = ls(k); rho_p = c * rho0 * lam / TV.lam_ref; rho = max(rho_p, TV.rho_floor_rel * rho0); flk(k) = rho > rho_p; u = y / rho;
        Ai = inv(H + rho * Lf); thr = lam / rho; %#ok<MINV>
        dfl = (lam < TV.dual_floor_below) * TV.dual_abs_rel * ng;       % precision floor only below the base grid
        rn = NaN; sn = NaN; ep = NaN; ed = NaN;
        for it = 1:TV.cap
            x = Ai * (g + rho * (Dt * (z - u)));
            Dx = Dm * x; zo = z; v = Dx + u; z = sign(v) .* max(abs(v) - thr, 0); u = u + Dx - z;
            rn = norm(Dx - z); sn = rho * norm(Dt * (z - zo));
            ep = sqrt(p) * TV.eps_abs + TV.eps_rel * max(norm(Dx), norm(z)); ed = dfl + TV.eps_rel * rho * norm(Dt * u);
            if rn <= ep && sn <= ed, cvk(k) = true; break, end
        end
        y = rho * u; Xs(:, k) = x; itk(k) = it; rhok(k) = rho; ck(k) = c; rk(k) = rn; sk(k) = sn; tk(k) = toc(t0);
        qk(k) = (rn / max(ep, realmin)) / max(sn / max(ed, realmin), 1e-12);
        fak(k) = dfl > TV.eps_rel * rho * norm(Dt * u);
        hk(k) = TV.hold_c_if_flat && nnz(z) == 0;                      % completely flat solution -> c unchanged
        if ~hk(k), c = min(max(c * min(max(sqrt(qk(k)), 1 / TV.c_step), TV.c_step), TV.c_min), TV.c_max); end
    end
    X = zeros(n, K); X(:, ord) = Xs;
    info = struct('lams', lams(:)', 'iters', zeros(1, K), 'converged', false(1, K), 'rho', zeros(1, K), 'c', zeros(1, K), 'rho_floored', false(1, K), 'dual_floor_active', false(1, K), ...
        'r', zeros(1, K), 's', zeros(1, K), 'q', zeros(1, K), 't', zeros(1, K), 'c_held', false(1, K), 'lam_last', ls(end), 'state', struct('x', x, 'z', z, 'y', y, 'c', c));
    info.iters(ord) = itk; info.converged(ord) = cvk; info.rho(ord) = rhok; info.c(ord) = ck; info.rho_floored(ord) = flk; info.dual_floor_active(ord) = fak;
    info.r(ord) = rk; info.s(ord) = sk; info.q(ord) = qk; info.t(ord) = tk; info.c_held(ord) = hk;
end
function R = lcurve(X, regfun, lams, H, g, yy, truth)
    % L-curve evaluation: residual via x'Hx - 2x'g + ||y||^2, signed 3-point Menger curvature on
    % (log rho, log eta), interior only (2 dropped at each end); kO = max corr with the coarse truth
    N = numel(lams); rho = zeros(N, 1); eta = rho; ct = rho;
    for k = 1:N
        x = X(:, k); rho(k) = sqrt(max(x' * H * x - 2 * x' * g + yy, 0)); eta(k) = regfun(x);
        if all(isfinite(x)) && std(x) > 0, cc = corrcoef(truth, x); ct(k) = cc(1, 2); else, ct(k) = NaN; end
    end
    lr = log(rho); le = log(eta); kappa = nan(N, 1);
    for k = 2:N-1
        a = [lr(k-1) le(k-1)]; b = [lr(k) le(k)]; c = [lr(k+1) le(k+1)]; ab = b - a; bc = c - b; ca = a - c;
        kappa(k) = 2 * (ab(1)*bc(2) - ab(2)*bc(1)) / (norm(ab) * norm(bc) * norm(ca));
    end
    kk = kappa; kk([1 2 N-1 N]) = NaN;
    [~, kL] = max(kk .* (kk > 0)); if ~any(kk > 0), [~, kL] = max(-kk); end
    [~, kO] = max(ct);
    R = struct('lams', lams, 'X', X, 'rho', rho, 'eta', eta, 'kappa', kappa, 'corr_truth', ct, 'kL', kL, 'kO', kO, 'lam_L', lams(kL), 'lam_O', lams(kO), 'x_L', X(:, kL), 'x_O', X(:, kO), 'kappa_L', kappa(kL));
end
function R = add_flags(R)
    for f = {'extended', false; 'extend_dir', ''; 'still_at_end_L', false; 'still_at_end_O', false; 'tv_no_corner', false; 'nn_all_converged', NaN; 'nn_cap_hit', NaN; 'nn_iters_max', NaN; 'nn_cert_max', NaN; 'tv_all_converged', NaN; 'tv_n_cap_hit', NaN; 'tv_iters_max', NaN; 'tv_iters_total', NaN; 'tv_n_lams', NaN; 'tv_n_floor_active', NaN; 'tv_n_rho_floored', NaN}'
        if ~isfield(R, f{1}), R.(f{1}) = f{2}; end
    end
end
function R = std_sweep(solver, regfun, lams, H, g, yy, truth, key)
    % lambda_L at the allowed-interval boundary (point 3 or N-2) ->
    % extend 4 decades in that direction (same spacing), redo the whole sweep once and re-select. lambda_O (oracle, uses the
    % truth) is evaluation only: it neither triggers nor steers the extension. Both endpoint flags are recorded in every case.
    X = zeros(numel(g), numel(lams)); for k = 1:numel(lams), X(:, k) = solver(lams(k)); end
    R = lcurve(X, regfun, lams, H, g, yy, truth); R = add_flags(R);
    N = numel(lams); dn = R.kL <= 3; up = R.kL >= N-2;
    fp = struct('kL', R.kL, 'kO', R.kO, 'n', N, 'lam_lo', lams(1), 'lam_hi', lams(end), 'end_L', dn || up, 'end_O', R.kO == 1 || R.kO == N, 'reason', 'none');
    if dn || up
        step = log10(lams(2) / lams(1)); lo = log10(lams(1)) - 4 * dn; hi = log10(lams(end)) + 4 * up;
        lams2 = logspace(lo, hi, round((hi - lo) / step) + 1);
        fp.reason = 'lambda_L at the boundary';
        fprintf('[s2g-recon][%s] first pass: lambda_L idx %d / lambda_O idx %d of %d; lambda_L at the boundary -> extend %s%s to [1e%g, 1e%g]\n', key, R.kL, R.kO, N, repmat('down ', 1, dn), repmat('up', 1, up), lo, hi);
        X = zeros(numel(g), numel(lams2)); for k = 1:numel(lams2), X(:, k) = solver(lams2(k)); end
        R = lcurve(X, regfun, lams2, H, g, yy, truth); R = add_flags(R); R.extended = true; R.extend_dir = strtrim([repmat('down ', 1, dn) repmat('up', 1, up)]);
    elseif fp.end_O
        fp.reason = 'lambda_O at a grid end: evaluation flag only, no extension';
        fprintf('[s2g-recon][%s] first pass: lambda_L idx %d / lambda_O idx %d of %d; lambda_O at a grid end: flagged, no extension\n', key, R.kL, R.kO, N);
    end
    N = numel(R.lams); R.still_at_end_L = R.kL <= 3 || R.kL >= N-2; R.still_at_end_O = R.kO == 1 || R.kO == N;
    R.first_pass_rec = fp;
end
function R = nonneg_sweep(H, g, yy, truth, lmax, NN, regfun)
    % FISTA to convergence on lam = lmax * 10.^rel_grid; extension upward only (numerical floor below). Only
    % lambda_L at the upper boundary extends; lambda_O at the upper grid end is flagged (evaluation only), not extended
    lams = lmax * 10.^NN.rel_grid;
    [X, inf1] = fista_nonneg_batch(H, g, lams, lmax, NN.delta, NN.cap, NN.check_every);
    R = lcurve(X, regfun, lams, H, g, yy, truth); R = add_flags(R);
    conv = inf1.converged; its = inf1.iters; cert = inf1.cert;
    N = numel(lams); up = R.kL >= N-2;
    fp = struct('kL', R.kL, 'kO', R.kO, 'n', N, 'lam_lo', lams(1), 'lam_hi', lams(end), 'end_L', R.kL <= 3 || up, 'end_O', R.kO == 1 || R.kO == N, 'reason', 'none');
    if ~up && (fp.end_L || fp.end_O)
        fp.reason = 'endpoint flagged, no extension (lower boundary = numerical floor; lambda_O is evaluation only)';
        fprintf('[s2g-recon][tiknn] first pass: lambda_L idx %d / lambda_O idx %d of %d; endpoint flagged, no extension\n', R.kL, R.kO, N);
    end
    if up
        rel2 = [NN.rel_grid, NN.rel_grid(end) + (0.25:0.25:NN.ext_up_decades)]; lams2 = lmax * 10.^rel2; newk = numel(lams)+1:numel(lams2);
        fp.reason = 'lambda_L at the upper boundary';
        fprintf('[s2g-recon][tiknn] first pass: lambda_L idx %d / lambda_O idx %d of %d; lambda_L at the upper boundary -> extend up to 1e%+g lambda_max\n', R.kL, R.kO, N, rel2(end));
        [X2, inf2] = fista_nonneg_batch(H, g, lams2(newk), lmax, NN.delta, NN.cap, NN.check_every);
        X = [X, X2]; conv = [conv, inf2.converged]; its = [its, inf2.iters]; cert = [cert, inf2.cert];
        R = lcurve(X, regfun, lams2, H, g, yy, truth); R = add_flags(R); R.extended = true; R.extend_dir = 'up'; N = numel(lams2);
    end
    R.still_at_end_L = R.kL <= 3 || R.kL >= N-2; R.still_at_end_O = R.kO == 1 || R.kO == N;
    R.nn_all_converged = all(conv); R.nn_cap_hit = nnz(~conv); R.nn_iters_max = max(its); R.nn_cert_max = max(cert);
    R.nn_converged = conv; R.nn_iters = its; R.nn_cert = cert; R.nn_t_eig_s = inf1.t_eig_s; R.nn_lambda_rel = log10(R.lams / lmax);
    R.nn_converged_L = conv(R.kL); R.nn_converged_O = conv(R.kO);
    R.first_pass_rec = fp;
end
function [kL, st] = tv_corner(kappa)
    N = numel(kappa); kk = kappa; kk([1 2 N-1 N]) = NaN; pos = kk > 0;
    if ~any(pos), kL = NaN; st = 'none'; return; end
    [~, kL] = max(kk .* pos);
    if kL == 3, st = 'low'; elseif kL == N-2, st = 'high'; else, st = 'interior'; end
end
function R = tv_sweep(tvfun, regfun, lams, H, g, yy, truth)
    % Corner only among interior points; boundary / none -> extend 4 decades (that direction; both if
    % none) once; still boundary / none -> no corner (lambda_L = NaN). lambda_O on that grid; if at a grid end, extend for lambda_O
    % only. Every grid is solved by tvfun = the converged, warm-started ADMM path (tv_path); an extended grid is a new path;
    % lambda_O extension points below the grid continue the path from its smallest lambda, points above start a new path.
    [X, I1] = tvfun(lams, []);
    R = lcurve(X, regfun, lams, H, g, yy, truth); R = add_flags(R); infos = {I1};
    [kL, st] = tv_corner(R.kappa); R.tv_corner_first = st; step = log10(lams(2) / lams(1));
    % The corner rule never reads lambda_O; first pass and lambda_O extra points are recorded apart
    fp = struct('kL', kL, 'kO', R.kO, 'n', numel(lams), 'lam_lo', lams(1), 'lam_hi', lams(end), 'end_L', ~strcmp(st, 'interior'), 'end_O', R.kO == 1 || R.kO == numel(lams), 'reason', 'none', 'corner_first', st);
    fprintf('[s2g-recon][tv] first pass: corner status "%s" (lambda_L idx %g) / lambda_O idx %d of %d\n', st, kL, R.kO, numel(lams));
    if ~strcmp(st, 'interior')
        dn = any(strcmp(st, {'low', 'none'})); up = any(strcmp(st, {'high', 'none'}));
        lo = log10(lams(1)) - 4 * dn; hi = log10(lams(end)) + 4 * up; lams2 = logspace(lo, hi, round((hi - lo) / step) + 1);
        fp.reason = sprintf('corner status %s', st);
        fprintf('[s2g-recon][tv] corner status "%s" on [1e%g, 1e%g] -> extend to [1e%g, 1e%g]\n', st, log10(lams(1)), log10(lams(end)), lo, hi);
        [X, I2] = tvfun(lams2, []); infos{end+1} = I2;
        R = lcurve(X, regfun, lams2, H, g, yy, truth); R = add_flags(R); R.tv_corner_first = st; R.extended = true; R.extend_dir = strtrim([repmat('down ', 1, dn) repmat('up', 1, up)]);
        [kL, st] = tv_corner(R.kappa); lams = lams2;
    end
    R.tv_corner_final = st; Ilast = infos{end};
    if strcmp(st, 'interior')
        R.kL = kL; R.lam_L = lams(kL); R.x_L = R.X(:, kL); R.kappa_L = R.kappa(kL); R.tv_no_corner = false;
    else
        R.kL = NaN; R.lam_L = NaN; R.x_L = nan(numel(g), 1); R.kappa_L = NaN; R.tv_no_corner = true;
        fprintf('[s2g-recon][tv] NO CORNER after extension (status "%s"): lambda_L undefined, not taken from the grid end\n', st);
    end
    N = numel(R.lams); R.still_at_end_L = false;
    nL = numel(infos);                                   % grids of the lambda_L path (first and extended)
    fp.L_n_lams = sum(cellfun(@(i) numel(i.converged), infos)); fp.L_cap_hit = sum(cellfun(@(i) nnz(~i.converged), infos));
    fp.O_extra_n = 0; fp.O_extra_cap_hit = 0; fp.O_extra_dir = ''; fp.corner_final = st;
    if R.kO == 1 || R.kO == N
        dn = R.kO == 1; lo = log10(R.lams(1)) - 4 * dn; hi = log10(R.lams(end)) + 4 * (~dn);
        extra = logspace(lo, hi, round((hi - lo) / step) + 1); extra = extra(extra < R.lams(1) * (1 - 1e-9) | extra > R.lams(end) * (1 + 1e-9));
        if dn, [Xe, I3] = tvfun(extra, Ilast.state); else, [Xe, I3] = tvfun(extra, []); end
        infos{end+1} = I3; ct = zeros(numel(extra), 1);
        for k = 1:numel(extra), x = Xe(:, k); if all(isfinite(x)) && std(x) > 0, cc = corrcoef(truth, x); ct(k) = cc(1, 2); else, ct(k) = NaN; end, end
        [cmax, ke] = max(ct);
        R.lambda_O_extension = struct('dir', repmat('down', 1, dn), 'n_points', numel(extra), 'best_corr', cmax);
        if cmax > R.corr_truth(R.kO), R.lam_O = extra(ke); R.x_O = Xe(:, ke); R.kO = NaN; end
        R.still_at_end_O = ~isnan(R.kO) || (ke == 1 || ke == numel(extra));
        fp.O_extra_n = numel(extra); fp.O_extra_cap_hit = nnz(~I3.converged); fp.O_extra_dir = strtrim([repmat('down', 1, dn) repmat('up', 1, ~dn)]);
        fprintf('[s2g-recon][tv] lambda_O at a grid end: %d evaluation-only points %s; lambda_L path frozen (%d lambdas, %d not converged); evaluation points %d not converged\n', ...
            numel(extra), fp.O_extra_dir, fp.L_n_lams, fp.L_cap_hit, fp.O_extra_cap_hit);
    end
    % convergence record over EVERY lambda solved (first grid, extended grid, lambda_O extension); the lambda_L path alone is in
    % the run record (first_pass_rec: L_n_lams, L_cap_hit) and the evaluation-only points apart (O_extra_n, O_extra_cap_hit)
    R.tv_info = infos;
    R.tv_n_lams = sum(cellfun(@(i) numel(i.converged), infos)); R.tv_n_cap_hit = sum(cellfun(@(i) nnz(~i.converged), infos));
    R.tv_all_converged = R.tv_n_cap_hit == 0; R.tv_iters_max = max(cellfun(@(i) max(i.iters), infos)); R.tv_iters_total = sum(cellfun(@(i) sum(i.iters), infos));
    R.tv_n_floor_active = sum(cellfun(@(i) nnz(i.dual_floor_active), infos)); R.tv_n_rho_floored = sum(cellfun(@(i) nnz(i.rho_floored), infos));
    R.tv_iters = Ilast.iters; R.tv_converged = Ilast.converged; R.tv_rho = Ilast.rho; R.tv_t = Ilast.t;
    if ~isnan(R.kL), R.tv_converged_L = Ilast.converged(R.kL); else, R.tv_converged_L = NaN; end
    fp.nL_grids = nL; R.first_pass_rec = fp;
end
function C = nan_criteria(cols)
    C = struct('lambda', NaN, 'idx', NaN); for k = 1:numel(cols), C.(cols{k}) = NaN; end
    C.c4_perm_mean = NaN; C.c4_perm_std = NaN; C.c7_peak_node_mm = [NaN NaN NaN]; C.c7_poscentroid_mm = [NaN NaN NaN]; C.c8_applicable = true; C.x_max = NaN; C.x_min = NaN; C.true_max = NaN;
end
function C = criteria(x, lam, J, y, truth, vessel_c, tumor_c, u, Vn, cn, tc, permidx, nonneg)
    % evaluation criteria c1-c8
    C = struct('lambda', lam); C.idx = NaN;
    C.c1_no_nan_inf = all(isfinite(x));
    C.c2_rel_residual = norm(J * x - y) / norm(y);
    C.c3_mag_ratio = max(x) / max(truth);
    if C.c1_no_nan_inf && std(x) > 0
        cc = corrcoef(x, vessel_c); C.c4_corr_vessel = cc(1, 2);
        pm = zeros(size(permidx, 2), 1); for p = 1:size(permidx, 2), cc = corrcoef(x(permidx(:, p)), vessel_c); pm(p) = cc(1, 2); end
        C.c4_perm_mean = mean(pm); C.c4_perm_std = std(pm); C.c4_perm_z = (C.c4_corr_vessel - mean(pm)) / std(pm);
        cc = corrcoef(x, truth); C.c6_corr_truth = cc(1, 2); cc = corrcoef(x, tumor_c); C.c6_corr_tumor = cc(1, 2);
    else
        [C.c4_corr_vessel, C.c4_perm_mean, C.c4_perm_std, C.c4_perm_z, C.c6_corr_truth, C.c6_corr_tumor] = deal(NaN);
    end
    tot = sum(abs(x) .* Vn); layers = {[0 0.2], [0.4 0.6], [0.8 1.0]}; sh = nan(1, 3);
    for l = 1:3, m = u >= layers{l}(1) & u < layers{l}(2) + (l == 3) * 1e-9; sh(l) = sum(abs(x(m)) .* Vn(m)) / tot; end
    C.c5_surface = sh(1); C.c5_mid = sh(2); C.c5_deep = sh(3); C.c5_surface_dominated = sh(1) > 0.8;
    [~, ip] = max(x); C.c7_peak_node_mm = cn(ip, :); C.c7_peak_dist_mm = norm(cn(ip, :) - tc);
    w = max(x, 0); if sum(w) > 0, cw = (w' * cn) / sum(w); C.c7_poscentroid_mm = cw; C.c7_poscentroid_dist_mm = norm(cw - tc); else, C.c7_poscentroid_mm = [NaN NaN NaN]; C.c7_poscentroid_dist_mm = NaN; end
    C.c8_neg_frac = mean(x < 0); C.c8_applicable = ~nonneg;
    C.x_max = max(x); C.x_min = min(x); C.true_max = max(truth);
end

function [J, data, stats] = jacobian_stnd_cw_persource(mesh, frequency, P, row_keep, C)
% JACOBIAN_STND_CW_PERSOURCE  CW 3D log-amplitude/mua Jacobian projected onto a coarse basis, assembled
% PER SOURCE as a sparse bilinear operator.
%
%   For source s the fine-mesh Jacobian row of pair (s,d) is  J_fine(k,:) = -(B_s * phi_d)' / A_k, with
%   B_s(i,j) = sum_e V_e * sum_k C(i,j,k) * phi_s(e_k)   (sparse, mass-matrix pattern), so that
%   G_s = Phi_D' * (B_s * P)  gives all detectors of s at once and  J_coarse(k,:) = -G_s(d,:) / A_k.
%   C(i,j,k) is the 4x4x4 element coefficient tensor of IntFG_tet4 (V-normalised), PROBED from the mex itself
%   by intfg_probe_coeffs (rather than assuming the closed form V/20, V/60, V/120).
%   The sign, the division by the boundary datum A_k = data.complex(k) and the row order (kept active links in
%   link-file order) are identical to NIRFAST build_jacobian_cw.
%
%   [J, data, stats] = jacobian_stnd_cw_persource(mesh, 0, P, row_keep, C)
%   P        : sparse [n_fine x n_coarse] projection;  row_keep : logical over ACTIVE links ([] = all)
%   C        : optional probed tensor (default: probe now; the probe result is returned in stats.probe)
%   stats    : t_fields, t_assembly_B, t_multiply, t_assembly (B + multiply), n_sources_looped, nnz_B_median, ...
%
% Field solves (forward phi, adjoint aphi, boundary data) follow NIRFAST 9.1 jacobian_stnd.m (3D, CW).
assert(mesh.dimension == 3, 'jacobian_stnd_cw_persource: 3D only');
assert(frequency == 0,      'jacobian_stnd_cw_persource: CW (frequency=0) only');
omega = 0; t0 = tic;
if nargin < 5 || isempty(C), [C, probe] = intfg_probe_coeffs(); stats.probe = probe; else, stats.probe = 'given'; end
%% ---- FEM system matrix (verbatim from jacobian_stnd, 3D path) ----
[ii, jj, ss] = gen_matrices_3d(mesh.nodes, sort(mesh.elements')', mesh.bndvtx, mesh.mua, mesh.kappa, mesh.ksi, mesh.c, omega);
junk = length(find(ii == 0));
MASS = sparse(ii(1:end-junk), jj(1:end-junk), ss(1:end-junk));
clear junk ii jj ss
if isfield(mesh, 'ident') == 1, MASS = bound_int(MASS, mesh); end
%% ---- Source vectors ----
ind = mesh.link(:,3) == 0; foo = mesh.link; foo(ind,:) = []; clear ind
source = unique(foo(:,1)); nsource = length(source); [nnodes, ~] = size(mesh.nodes);
qvec = spalloc(nnodes, nsource, nsource*100);
for k = 1:nsource
    s_ind = mesh.source.num == source(k);
    if mesh.source.fwhm(s_ind) == 0
        qvec(:,k) = gen_source_point(mesh, mesh.source.coord(s_ind,1:3));
    else
        qvec(:,k) = gen_source(mesh.nodes, sort(mesh.elements')', mesh.dimension, mesh.source.coord(s_ind,:), mesh.source.fwhm(s_ind));
    end
end
MASS = real(MASS); qvec = real(qvec);
%% ---- Forward + adjoint fields (fine mesh) ----
[data.phi, mesh.R] = get_field(MASS, mesh, qvec); clear qvec
qvec = real(gen_source_adjoint(mesh));
[data.aphi] = get_field(conj(MASS), mesh, conj(qvec)); clear qvec MASS
[data.complex] = get_boundary_data(mesh, data.phi);
data.link = mesh.link;
data2_complex = data.complex; data2_complex(data.link(:,3) == 0, :) = [];
stats.t_fields = toc(t0);
%% ---- Per-source sparse assembly + one multiply per source ----
t1 = tic;
meas = unique(foo(:,2));
nrow = size(foo, 1);
if nargin < 4 || isempty(row_keep), row_keep = true(nrow, 1); end
assert(numel(row_keep) == nrow, 'row_keep must have one entry per active link');
[~, sn_all] = ismember(foo(:,1), source); [~, dn_all] = ismember(foo(:,2), meas);
kept = find(row_keep(:)); nk = numel(kept); pos = zeros(nrow, 1); pos(kept) = 1:nk;
ncoarse = size(P, 2); ncol = nnodes;
J.coarse = zeros(nk, ncoarse);
elems = sort(mesh.elements, 2); V = mesh.element_area(:); ne = size(elems, 1);
[II, JJ] = ndgrid(1:4, 1:4); II = II(:); JJ = JJ(:);            % 16 (i,j) pairs, i fastest
rows = elems(:, II); cols = elems(:, JJ);                       % [ne x 16]
Cij = reshape(C, 16, 4);                                        % Cij(p, k) = C(i,j,k), p = i + 4(j-1)
PhiD = full(real(data.aphi)); Ac = real(data2_complex(:));
tB = 0; tM = 0; nloop = 0; nnzB = zeros(nsource, 1);
for s = 1:nsource
    ks = kept(sn_all(kept) == s);
    if isempty(ks), continue; end
    nloop = nloop + 1;
    ta = tic;
    phis = full(real(data.phi(:, s)));
    vals = (phis(elems) * Cij') .* V;                           % [ne x 16]: V_e * sum_k C(i,j,k) phi_s(e_k)
    B = sparse(rows(:), cols(:), vals(:), ncol, ncol);          % one vectorised sparse() call per source
    nnzB(s) = nnz(B);
    tB = tB + toc(ta); tb = tic;
    G = PhiD(:, dn_all(ks))' * (B * P);                         % [numel(ks) x ncoarse]
    J.coarse(pos(ks), :) = -G ./ Ac(ks);
    tM = tM + toc(tb);
end
J.complete = [];
stats.t_assembly_B = tB; stats.t_multiply = tM; stats.t_assembly = toc(t1); stats.t_total = toc(t0);
stats.n_sources_looped = nloop; stats.n_sources = nsource; stats.n_rows_out = nk; stats.n_active = nrow;
stats.nnz_B_median = median(nnzB(nnzB > 0)); stats.n_fine = ncol; stats.n_coarse = ncoarse; stats.n_tets = ne;
stats.bytes_Jcoarse = numel(J.coarse) * 8; stats.bytes_fields = numel(data.phi) * 8 + numel(data.aphi) * 8;
stats.bytes_B_typical = stats.nnz_B_median * 12 + 16 * ne * 8 * 3;   % B (nnz*12 B) + the [ne x 16] rows/cols/vals triplets
end

function [C, probe] = intfg_probe_coeffs()
% Probe the 4x4x4 coefficient tensor of IntFG_tet4 on ONE tetrahedron with unit vectors (16 calls), plus a
% proportionality check against element_area. C(i, j, k): i = output node, j = adjoint (detector) node,
% k = direct (source) node  - from IntFG_tet4.c: Jr[i] += dphi[k] * aphi[j] * IntFFF(i,j,k) * element_area.
nodes = [0 0 0; 1 0 0; 0 1 0; 0 0 1]; elems = [1 2 3 4];
C = zeros(4, 4, 4); I4 = eye(4);
for j = 1:4
    for k = 1:4
        C(:, j, k) = IntFG_tet4(nodes, elems, 1.0, I4(:, k), I4(:, j));
    end
end
% proportionality: element_area 2.5 must scale every coefficient by 2.5
C25 = zeros(4, 4, 4);
for j = 1:4, for k = 1:4, C25(:, j, k) = IntFG_tet4(nodes, elems, 2.5, I4(:, k), I4(:, j)); end, end
probe.prop_max_rel_dev = max(abs(C25(:) - 2.5 * C(:))) / max(abs(C25(:)));
% pattern classes
same3 = []; same2 = []; dist3 = [];
for i = 1:4, for j = 1:4, for k = 1:4
    nu = numel(unique([i j k]));
    if nu == 1, same3(end+1) = C(i,j,k); elseif nu == 2, same2(end+1) = C(i,j,k); else, dist3(end+1) = C(i,j,k); end %#ok<AGROW>
end, end, end
probe.val_iii = unique(same3); probe.val_iij = unique(same2); probe.val_ijk = unique(dist3);
probe.expected_iii = 1/20; probe.expected_iij = 1/60; probe.expected_ijk = 1/120;
probe.rel_dev_iii = max(abs(same3 - 1/20)) / (1/20); probe.rel_dev_iij = max(abs(same2 - 1/60)) / (1/60); probe.rel_dev_ijk = max(abs(dist3 - 1/120)) / (1/120);
probe.pattern_consistent = numel(probe.val_iii) == 1 && numel(probe.val_iij) == 1 && numel(probe.val_ijk) == 1;
probe.symmetric = max(abs(C(:) - reshape(permute(C, [2 1 3]), [], 1))) == 0 && max(abs(C(:) - reshape(permute(C, [1 3 2]), [], 1))) == 0;
probe.C = C; probe.n_calls = 32;
fprintf('[probe] IntFG_tet4 coefficients (element_area 1): iii %s, iij %s, ijk %s ; expected 1/20 1/60 1/120 -> rel dev %.3e %.3e %.3e ; pattern consistent %d, symmetric %d, proportional to element_area (rel dev %.1e)\n', ...
    mat2str(probe.val_iii, 12), mat2str(probe.val_iij, 12), mat2str(probe.val_ijk, 12), probe.rel_dev_iii, probe.rel_dev_iij, probe.rel_dev_ijk, probe.pattern_consistent, probe.symmetric, probe.prop_max_rel_dev);
end

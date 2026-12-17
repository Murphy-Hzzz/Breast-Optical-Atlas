function R = s2g_forward_variant(M, opt, src, det, vdir, name, src_fixed)
% S2G_FORWARD_VARIANT  CW forward model of ONE optode set on the fine mesh (NIRFAST 9.1, homogeneous and heterogeneous models).
%   M, opt   : fine mesh struct and optics (mesh.mat: M, optics)
%   src, det : [n x 3] WRITTEN positions (plate nodes)
%   vdir, name: folder and base name of the NIRFAST files written here (<name> heterogeneous, <name>_hom homogeneous)
%   src_fixed: []            -> normal case: the hom (homogeneous reference) files are written without 'fixed', so NIRFAST
%                               load_mesh moves the sources (move_source with the hom mesh's 1/mean(mus')) and projects the detectors
%                               (move_detector);
%              [n_src x 3]   -> rescue R1: the hom .source file carries 'fixed' and these positions (the detectors as above).
% The hom mesh is loaded FIRST. The het (heterogeneous, "measured") files then get the positions NIRFAST USED in the hom
%   load, for sources AND detectors, written with the 'fixed' flag and %.17g (a double survives this text round trip exactly), so
%   the het load does not move anything.
% Assertion: the het and hom source and detector coordinates are identical (difference exactly 0); otherwise error
%   'S2G:positions_differ' (the case stops). Also asserted: both het flags are 'fixed', and the detector interpolation exists in
%   both loads or in neither.
% Defence (b) is decided on the hom load: moved = hom position differs from the written plate node by > 1e-6 mm.
% Per source   : written / used position, move_len (het = hom), moved, containing element (mytsearchn), mean-ratio quality,
%                negative-node fraction of the forward field (real part of data.phi) for het and hom
% Per detector : position (hom load; het identical), containing element, quality, negative-node fraction of the ADJOINT field for
%                het and hom (as jacobian_stnd_cw_persource.m: gen_matrices_3d -> MASS (real) -> gen_source_adjoint (real) -> get_field)
% Per pair     : amp_het, amp_hom = NIRFAST data.amplitude = |data.complex| (>= 0), and the SIGNED boundary values
%                sgn_het, sgn_hom = real(data.complex * exp(-0.15i)) (CW source term phase 0.15 rad; defence (d)).
if ~exist(vdir, 'dir'), mkdir(vdir); end
t0 = tic;
mesh_name = fullfile(vdir, name); mesh_name_hom = [mesh_name '_hom'];
n = size(M.nodes, 1);
% all arrays as double before writing (an integer-class bndvtx would turn the concatenated node block integer)
nodes = double(M.nodes); elems = double(M.elements); bndvtx = double(M.bndvtx); region = double(opt.node_region);
stage2_write_nirfast(mesh_name, nodes, elems, bndvtx, double(opt.node_mua), double(opt.node_musp), opt.ri, region, src, det);
stage2_write_nirfast(mesh_name_hom, nodes, elems, bndvtx, opt.mua_bg*ones(n,1), opt.musp_bg*ones(n,1), opt.ri, ones(n,1), src, det);
if ~isempty(src_fixed)
    assert(isequal(size(src_fixed), size(src)), 'S2G: src_fixed must be [n_src x 3]');
    write_fixed([mesh_name_hom '.source'], src_fixed, true);
end
R = struct(); R.name = name; R.vdir = vdir; R.src_written = src; R.det_written = det; R.src_fixed_given = ~isempty(src_fixed);
% ---- hom first: NIRFAST positions ----
t = tic; mo = load_mesh(mesh_name_hom); R.t_load_hom = toc(t);
src_hom = mo.source.coord; det_hom = mo.meas.coord; hom_intf = isfield(mo.meas, 'int_func');
% ---- het files: the hom positions, fixed (sources and detectors) ----
write_fixed([mesh_name '.source'], src_hom, true);
write_fixed([mesh_name '.meas'], det_hom, false);
t = tic; mh = load_mesh(mesh_name); R.t_load_het = toc(t);
if ~(mh.source.fixed == 1 && mh.meas.fixed == 1)
    error('S2G:not_fixed', '%s: het load did not read the fixed flags (source %d, meas %d)', name, mh.source.fixed, mh.meas.fixed);
end
if ~(isequal(size(mh.source.coord), size(src_hom)) && isequal(mh.source.coord, src_hom) && isequal(size(mh.meas.coord), size(det_hom)) && isequal(mh.meas.coord, det_hom))
    error('S2G:positions_differ', '%s: het / hom optode coordinates differ (sources max %.3g mm, detectors max %.3g mm)', name, ...
        max(vecnorm(mh.source.coord - src_hom, 2, 2)), max(vecnorm(mh.meas.coord - det_hom, 2, 2)));
end
if isfield(mh.meas, 'int_func') ~= hom_intf
    error('S2G:interp_differs', '%s: detector interpolation present in one load only (het %d, hom %d)', name, isfield(mh.meas, 'int_func'), hom_intf);
end
R.src_used = mh.source.coord; R.det_used = mh.meas.coord; R.src_used_hom = src_hom; R.det_used_hom = det_hom;
R.src_hetmhom_mm = sqrt(sum((R.src_used - src_hom).^2, 2)); R.det_hetmhom_mm = sqrt(sum((R.det_used - det_hom).^2, 2));
R.positions_identical = true;                                    % asserted above (difference exactly 0)
R.scatt_dist_het = 1 / mean(mh.mus); R.scatt_dist_hom = 1 / mean(mo.mus);   % NIRFAST's move step would differ; only the hom one is used
% ---- forward + adjoint, hom ----
t = tic; do = femdata_stnd(mo, 0); R.t_fwd_hom = toc(t);
R.neg_src_hom = mean(real(full(do.phi)) < 0, 1)';
R.amp_hom = do.amplitude(:); R.sgn_hom = real(do.complex(:) * exp(-0.15i)); link = do.link; clear do
t = tic; R.neg_det_hom = adjoint_negfrac(mo); R.t_adj_hom = toc(t);
[ei, ~] = mytsearchn(mo, R.src_used); R.src_elem = ei(:); R.src_inside = ~isnan(ei(:)); R.src_q = elem_quality(mo, ei);
[ed, ~] = mytsearchn(mo, R.det_used); R.det_elem = ed(:); R.det_inside = ~isnan(ed(:)); R.det_q = elem_quality(mo, ed);
clear mo
% ---- forward + adjoint, het ----
t = tic; dh = femdata_stnd(mh, 0); R.t_fwd_het = toc(t);
R.neg_src_het = mean(real(full(dh.phi)) < 0, 1)';
R.amp_het = dh.amplitude(:); R.sgn_het = real(dh.complex(:) * exp(-0.15i)); assert(isequal(dh.link, link)); clear dh
t = tic; R.neg_det_het = adjoint_negfrac(mh); R.t_adj_het = toc(t); clear mh
% ---- optode geometry ----
R.link = link;
R.src_move_len = sqrt(sum((R.src_used - src).^2, 2));           % het (= hom) position vs written
R.src_move_len_hom = sqrt(sum((R.src_used_hom - src).^2, 2));
R.src_moved_het = R.src_move_len > 1e-6; R.src_moved_hom = R.src_move_len_hom > 1e-6;
R.src_moved = R.src_moved_hom;                                   % defence (b): the hom load decides (het identical by construction)
R.det_move_len = sqrt(sum((R.det_used - det).^2, 2));
R.neg_src = max(R.neg_src_het, R.neg_src_hom); R.neg_det = max(R.neg_det_het, R.neg_det_hom);   % defence (c) metric
bad = ~isfinite([R.amp_het; R.amp_hom; R.sgn_het; R.sgn_hom]);
if any(bad), error('S2G:forward_nonfinite', '%s: %d non-finite forward values (amplitudes / signed values)', name, nnz(bad)); end
R.t_total = toc(t0);
fprintf('[fwd-variant-s2g] %s: positions het = hom (max |diff| src %.3g det %.3g mm) | hom move step %.4f mm | src %d (moved %d) det %d pairs %d | neg_src max %.3f (>0.5: %d) neg_det max %.3f (>0.5: %d) | sgn<=0 het %d hom %d | %.1fs\n', ...
    name, max([R.src_hetmhom_mm; 0]), max([R.det_hetmhom_mm; 0]), R.scatt_dist_hom, size(src,1), nnz(R.src_moved), size(det,1), numel(R.amp_het), max([R.neg_src; 0]), nnz(R.neg_src > 0.5), ...
    max([R.neg_det; 0]), nnz(R.neg_det > 0.5), nnz(R.sgn_het <= 0), nnz(R.sgn_hom <= 0), R.t_total);
end

function write_fixed(fn, P, is_source)
% NIRFAST 'fixed' optode file (new format: 'fixed' line, then the column headings); %.17g round-trips a double exactly
fid = fopen(fn, 'w');
if is_source
    fprintf(fid, 'fixed\nnum\tx\ty\tz\tfwhm\n'); fprintf(fid, '%d\t%.17g\t%.17g\t%.17g\t0\n', [(1:size(P,1)); P']);
else
    fprintf(fid, 'fixed\nnum\tx\ty\tz\n'); fprintf(fid, '%d\t%.17g\t%.17g\t%.17g\n', [(1:size(P,1)); P']);
end
fclose(fid);
end

function nf = adjoint_negfrac(mesh)
% verbatim field solve of jacobian_stnd_cw_persource.m (3-D, CW) restricted to the adjoint fields
[ii, jj, ss] = gen_matrices_3d(mesh.nodes, sort(mesh.elements')', mesh.bndvtx, mesh.mua, mesh.kappa, mesh.ksi, mesh.c, 0);
junk = length(find(ii == 0));
MASS = sparse(ii(1:end-junk), jj(1:end-junk), ss(1:end-junk)); clear ii jj ss
if isfield(mesh, 'ident') == 1, MASS = bound_int(MASS, mesh); end
MASS = real(MASS);
qvec = real(gen_source_adjoint(mesh));
aphi = get_field(conj(MASS), mesh, conj(qvec));
nf = mean(real(full(aphi)) < 0, 1)';
end

function q = elem_quality(mesh, ei)
q = nan(numel(ei), 1);
e = [1 2; 1 3; 1 4; 2 3; 2 4; 3 4];
for k = find(~isnan(ei(:)))'
    v = mesh.nodes(mesh.elements(ei(k), 1:4), :); V = abs(det([v(2,:)-v(1,:); v(3,:)-v(1,:); v(4,:)-v(1,:)])) / 6;
    l2 = sum((v(e(:,1),:) - v(e(:,2),:)).^2, 2); q(k) = 12 * (3 * V)^(2/3) / sum(l2);
end
end

function F = s2f_forward_pack(R, Lv, gap, thr, mu_eff)
% S2F_FORWARD_PACK  Forward result of one optode layout plus its layout annotations, as saved in forward_<V>.mat.
% Link window (written = plate-node positions): rows in the window satisfy gap - thr <= d_sd <= gap + ln(100)/mu_eff, thr = the
% layout self-check tolerance (2 x tol_plate). floor_value = 1e-12 * max(A_hom) over finite pairs (detection floor).
F = R; F.src_pass = Lv.src_pass; F.det_pass = Lv.det_pass; F.src_node_id = Lv.src_node_id; F.det_node_id = Lv.det_node_id;
F.dfree_src = Lv.dfree_src; F.dfree_det = Lv.dfree_det;
link = R.link; sd = vecnorm(R.src_written(link(:,1),:) - R.det_written(link(:,2),:), 2, 2);
F.sd_dists = sd; F.in_R100 = sd >= gap - thr & sd <= gap + log(100) / mu_eff; F.in_R10 = sd >= gap - thr & sd <= gap + log(10) / mu_eff;
F.amp_finite = F.amp_het > 0 & F.amp_hom > 0 & isfinite(F.amp_het) & isfinite(F.amp_hom);
F.floor_value = 1e-12 * max(F.amp_hom(F.amp_finite));
F.link_window = [gap - thr, gap + log(100) / mu_eff];
end

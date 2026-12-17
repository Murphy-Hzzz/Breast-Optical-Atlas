function stage2_write_nirfast(mesh_name, nodes, elems, bndvtx, node_mua, node_musp, ri, region, src, det)
% STAGE2_WRITE_NIRFAST  Write NIRFAST 9.1 'stnd' mesh files (node/elem/param/region/source/meas/link).
% ALL source-detector pairs are written active (link column 3 == 1). Point sources (fwhm 0).
n = size(nodes, 1);
fid = fopen([mesh_name '.node'], 'w');
fprintf(fid, '%d\t%.15g\t%.15g\t%.15g\n', [bndvtx(:)'; nodes']);
fclose(fid);
fid = fopen([mesh_name '.elem'], 'w');
fprintf(fid, '%d\t%d\t%d\t%d\n', elems(:, 1:4)');
fclose(fid);
fid = fopen([mesh_name '.param'], 'w');
fprintf(fid, 'stnd\n');
kappa = 1 ./ (3 * (node_mua(:) + node_musp(:)));
fprintf(fid, '%.6g %.6g %.4g\n', [node_mua(:)'; kappa'; ri * ones(1, n)]);
fclose(fid);
fid = fopen([mesh_name '.region'], 'w');
fprintf(fid, '%d\n', region(:));
fclose(fid);
fid = fopen([mesh_name '.source'], 'w');
fprintf(fid, 'num\tx\ty\tz\tfwhm\n');
fprintf(fid, '%d\t%.15g\t%.15g\t%.15g\t0\n', [(1:size(src,1)); src']);
fclose(fid);
fid = fopen([mesh_name '.meas'], 'w');
fprintf(fid, 'num\tx\ty\tz\n');
fprintf(fid, '%d\t%.15g\t%.15g\t%.15g\n', [(1:size(det,1)); det']);
fclose(fid);
fid = fopen([mesh_name '.link'], 'w');
fprintf(fid, 'source\tdetector\tactive\n');
[DI, SI] = meshgrid(1:size(det,1), 1:size(src,1));      % source-major order: for each source, all detectors
fprintf(fid, '%d\t%d\t1\n', [reshape(SI', 1, []); reshape(DI', 1, [])]);
fclose(fid);
end

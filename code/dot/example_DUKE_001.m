%% example_DUKE_001.m - recompute the DOT pipeline of one released case and compare it with the released files.
% Run in a fresh MATLAB session after editing the two paths below. DUKE_001 is one of the 12 cases with noise-free controls.
% Expected run time with 2 computational threads: forward about 3 min, channel selection under 1 min, Jacobian about 3 min,
% reconstructions about 10-15 min (noisy and noise-free sweeps; the reconstruction recomputes the Jacobian). Memory: the
% DUKE_001 Jacobian alone is 67,767 x 2,780 doubles (1.5 GB).
nirfast  = '/path/to/NIRFAST-9.1';                        % folder that contains NIRFAST's toolbox/
case_dir = '/path/to/Publish_data/Good/DUKE_001';         % released case folder (only read)
work     = tempname;                                     % use a fresh folder on every run

addpath(fileparts(mfilename('fullpath')));                % code/dot
dot_setup(nirfast);

% 1) copy the recomputation inputs: DOT_Recon/mesh.mat, layouts.mat, stepA.json and case_summary.json
dot_prepare_case(case_dir, work, 'recompute');
% 2) module 1: forward model + noise (work/nirfast_La/, forward_La.mat, noise_La_0.01.mat), then channel selection (select.mat)
run_dot_forward(work);
run_dot_select(work);
% 3) module 2: Jacobian of the kept rows (optionally saved with a second argument)
[J, Jinfo] = run_dot_jacobian(work);
fprintf('J: %d x %d, finite: %d\n', size(J, 1), size(J, 2), all(isfinite(J(:)))); clear J
% 4) module 3: five reconstructions with L-curve selection (noise-free sweeps as released for this control case)
run_dot_recon(work, fullfile(work, 'recon'), 'noisefree_also', true);
% 5) compare with the released DOT_Recon files
C = dot_compare_release(work, case_dir);

% Reconstruction only, from the released measurements and selection (no forward model):
%   work2 = tempname;
%   dot_prepare_case(case_dir, work2, 'published');
%   run_dot_recon(work2, fullfile(work2, 'recon'), 'noisefree_also', true);
%   C2 = dot_compare_release(work2, case_dir);

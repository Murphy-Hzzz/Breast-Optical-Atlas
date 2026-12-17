function dot_setup(nirfast_root)
% DOT_SETUP  Put the DOT code (this folder and forward/, jacobian/, recon/) and NIRFAST 9.1 on the MATLAB path.
%   dot_setup('/path/to/NIRFAST-9.1')   % the folder that contains NIRFAST's toolbox/ (or set the environment variable NIRFAST_ROOT)
% Requirements: MATLAB (R2023a in the original runs), Statistics and Machine Learning Toolbox (knnsearch), NIRFAST 9.1 (NIRFASTMatlab)
% with the compiled mex files for your platform. iso2mesh is not needed: the released meshes are used.
assert(usejava('jvm'), 'dot_setup: dot_prepare_case requires MATLAB with the JVM enabled');
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here, 'forward'), fullfile(here, 'jacobian'), fullfile(here, 'recon'));
if nargin < 1 || isempty(nirfast_root), nirfast_root = getenv('NIRFAST_ROOT'); end
if isempty(nirfast_root) || ~isfolder(fullfile(nirfast_root, 'toolbox'))
    error('dot_setup:nirfast', 'Give the NIRFAST 9.1 folder (the one that contains toolbox/), e.g. dot_setup(''/opt/NIRFAST-9.1'').');
end
addpath(genpath(fullfile(nirfast_root, 'toolbox')));
need = {'load_mesh', 'femdata_stnd', 'gen_matrices_3d', 'IntFG_tet4', 'get_field', 'gen_source_adjoint', 'get_boundary_data', ...
        'gen_source_point', 'bound_int', 'mytsearchn', 'move_source', 'move_detector'};
miss = need(cellfun(@(f) exist(f) == 0, need)); %#ok<EXIST>
if ~isempty(miss)
    error('dot_setup:missing', 'NIRFAST functions not found (check the folder and the mex files for your platform): %s', strjoin(miss, ', '));
end
if exist('knnsearch') == 0 %#ok<EXIST>
    warning('dot_setup:stats', 'knnsearch not found: the Jacobian projection needs the Statistics and Machine Learning Toolbox.');
end
fprintf('[dot_setup] DOT code: %s\n[dot_setup] NIRFAST:  %s\n', here, nirfast_root);
end

function work = dot_prepare_case(case_dir, work, mode)
% DOT_PREPARE_CASE  Copy the inputs of one released case into a new work folder. The release itself is never modified.
%   work = dot_prepare_case('Publish_data/Good/DUKE_001', 'dot_work/DUKE_001')                  % mode 'recompute'
%   work = dot_prepare_case('Publish_data/Good/DUKE_001', 'dot_work/DUKE_001_pub', 'published')
% mode 'recompute' (default): the inputs needed to recompute the forward data, channel selection, Jacobian and reconstructions:
%     DOT_Recon/mesh.mat     fine mesh M, nodal optical properties (optics), coarse mesh, configuration (cfg)
%     DOT_Recon/layouts.mat  optode layouts L.La (used) and L.L0
%     DOT_Recon/stepA.json   layout record (D-class flag)
%     case_summary.json      compression tier (record only)
% mode 'published': in addition the released measurements and channel selection, to rerun only the Jacobian and the
%     reconstructions: DOT_Recon/forward_La.mat, DOT_Recon/noise_La_0.01.mat, DOT_Recon/select.mat, DOT_Recon/nirfast_La/.
% The work folder must not exist yet (or be empty) and must lie outside the data tree. Good and Fair cases only.
if nargin < 3 || isempty(mode), mode = 'recompute'; end
case_dir = char(case_dir); work = char(work);
case_dir = canonical(case_dir);
src = fullfile(case_dir, 'DOT_Recon');
assert(isfile(fullfile(src, 'mesh.mat')), 'dot_prepare_case: %s has no DOT_Recon/mesh.mat (Good and Fair cases only)', case_dir);
% Resolve both paths before creating anything. Keep the work folder outside the atlas.
work = canonical(work);
grade_dir = fileparts(case_dir);
atlas_dir = fileparts(grade_dir);
if ~isfile(fullfile(atlas_dir, 'cases.csv')), atlas_dir = case_dir; end
assert(~startsWith([work filesep], [atlas_dir filesep], 'IgnoreCase', ispc), ...
    'dot_prepare_case: choose a work folder outside the dataset');
files = {'mesh.mat', 'layouts.mat', 'stepA.json'};
switch mode
    case 'recompute'
    case 'published', files = [files, {'forward_La.mat', 'noise_La_0.01.mat', 'select.mat'}];
    otherwise, error('dot_prepare_case: mode must be ''recompute'' or ''published''');
end
for k = 1:numel(files)
    assert(isfile(fullfile(src, files{k})), 'dot_prepare_case: missing %s', files{k});
end
assert(isfile(fullfile(case_dir, 'case_summary.json')), 'dot_prepare_case: missing case_summary.json');
if strcmp(mode, 'published')
    assert(isfolder(fullfile(src, 'nirfast_La')), 'dot_prepare_case: missing nirfast_La');
end
if isfolder(work)
    entries = dir(work);
    assert(all(ismember({entries.name}, {'.', '..'})), 'dot_prepare_case: work folder %s is not empty', work);
else
    mkdir(work);
end
for k = 1:numel(files)
    copyfile(fullfile(src, files{k}), fullfile(work, files{k}));
end
copyfile(fullfile(case_dir, 'case_summary.json'), fullfile(work, 'case_summary.json'));
if strcmp(mode, 'published')
    copyfile(fullfile(src, 'nirfast_La'), fullfile(work, 'nirfast_La'));
end
% Record which inputs were copied so a comparison cannot mistake them for new calculations.
G = load(fullfile(work, 'mesh.mat'), 'cfg');
case_id = G.cfg.case_id;
save(fullfile(work, 'dot_inputs.mat'), 'case_id', 'mode', '-v7');
fprintf('[dot_prepare_case] %s -> %s (%s)\n', case_dir, work, mode);
end

function p = canonical(p)
p = char(java.io.File(p).getCanonicalPath());
end

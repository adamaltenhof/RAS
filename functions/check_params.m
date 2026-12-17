function ids = check_params(root)
%CHECK_PARAMS  Check every RAS parameter file (*.yaml) under a folder.
%
%   check_params('.')      % from the repository root
%
%   Each file must parse with read_yaml, pass run_ras's field checks (id equal to the file
%   name, required fields, valid components), and have an id used by no other file.
%   Errors on the first problem; returns the list of ids when all files pass.

if nargin < 1, root = '.'; end
files = dir(fullfile(root, '**', '*.yaml'));
ids = {};
for f = files'
    path = fullfile(f.folder, f.name);
    run_ras(path, 'CheckOnly', true);
    p = read_yaml(path);
    if any(strcmp(ids, p.id))
        error('check_params:duplicate', 'id "%s" is used by more than one file (%s).', p.id, path);
    end
    ids{end+1} = p.id; %#ok<AGROW>
end
fprintf('%d parameter files OK: %s\n', numel(ids), strjoin(ids, ', '));
end

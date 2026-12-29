function files = pack_existing_runs(subject_root,runs,output_dir)
% Build bundles for explicitly selected, completed legacy runs in staging.
% runs is a table with subject and run (yyyyMMdd_HHmmss) text columns.
% This procedure never removes loose files or reads recording waveforms.
assert(istable(runs) && height(runs)>0 && all(ismember({'subject','run'}, ...
    runs.Properties.VariableNames)),'pack_existing_runs:Manifest', ...
    'Supply at least one subject and run.')
subjects = string(runs.subject);
stamps = string(runs.run);
assert(iscolumn(subjects) && iscolumn(stamps) && ...
    all(~cellfun('isempty',regexp(cellstr(subjects),'^[A-Za-z0-9][A-Za-z0-9_-]*$','once'))) && ...
    all(~cellfun('isempty',regexp(cellstr(stamps),'^\d{8}_\d{6}$','once'))), ...
    'pack_existing_runs:Manifest','Invalid subject or run identifier.')
assert(isfolder(output_dir),'pack_existing_runs:Destination', ...
    'Choose an existing staging directory.')
files = fullfile(output_dir,subjects+"_diagnostics_"+stamps+".h5");
assert(numel(unique(files))==height(runs) && ~any(isfile(files) | isfolder(files)), ...
    'pack_existing_runs:Collision','Duplicate run or existing output.')

folders = fullfile(subject_root,subjects,"clinical");
for k = 1:height(runs)
    log = fullfile(folders(k),subjects(k)+"_alignment_"+stamps(k)+".log");
    limits = fullfile(folders(k),subjects(k)+"_usable_range_"+stamps(k)+".csv");
    fit = fullfile(folders(k),subjects(k)+"_physiology_"+stamps(k)+".mat");
    assert(isfile(log) && contains(fileread(log),'Alignment complete.') && ...
        isfile(limits) && isfile(fit),'pack_existing_runs:Incomplete', ...
        'Missing completion log, range, or fit for %s at %s.',subjects(k),stamps(k))
end
for k = 1:height(runs)
    write_alignment_diagnostics(folders(k),subjects(k),stamps(k),files(k),'complete')
    fprintf('Verified diagnostics %d/%d  %s\n',k,height(runs),files(k))
end
end

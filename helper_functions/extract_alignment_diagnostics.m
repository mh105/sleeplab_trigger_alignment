function paths = extract_alignment_diagnostics(filename,output_dir)
% Restore the exact CSV and MAT files from one run into a new directory.
% Only deserialize MAT files from trusted sources. This helper copies bytes.

assert(isequal(double(h5readatt(filename,'/','schema_version')),1), ...
    'extract_alignment_diagnostics:Schema','Unsupported diagnostics schema.')
assert(~isfolder(output_dir) && ~isfile(output_dir), ...
    'extract_alignment_diagnostics:Destination','Choose a new output directory.')
subject = char(h5readatt(filename,'/','subject'));
stamp = char(h5readatt(filename,'/','run'));
assert(~isempty(regexp(subject,'^[A-Za-z0-9][A-Za-z0-9_-]*$','once')) && ...
    ~isempty(regexp(stamp,'^\d{8}_\d{6}$','once')), ...
    'extract_alignment_diagnostics:Name','Invalid subject or run identifier.')
pattern = ['^' subject '_physiology_' stamp '(?:_[a-zA-Z0-9_]+)?\.(csv|mat)$'];
range_name = [subject '_usable_range_' stamp '.csv'];

% Check the entire run before creating a destination. A partial alignment
% can contain only CSVs. Never use a path from an HDF5 attribute as a name.
root = h5info(filename);
assert(isempty(root.Links),'extract_alignment_diagnostics:Name','Unexpected link in the archive.')
names = strings(0,1);
payloads = {};
for k = 1:numel(root.Groups)
    group = root.Groups(k);
    if strcmp(group.Name,'/source_csv')
        extension = '.csv';
    elseif strcmp(group.Name,'/matlab')
        extension = '.mat';
    else
        continue
    end
    assert(isempty(group.Groups) && isempty(group.Links), ...
        'extract_alignment_diagnostics:Name','Unexpected subgroup or link in %s.',group.Name)
    for j = 1:numel(group.Datasets)
        name = group.Datasets(j).Name;
        assert(endsWith(name,extension) && ...
            (strcmp(name,range_name) || ~isempty(regexp(name,pattern,'once'))), ...
            'extract_alignment_diagnostics:Name','Unexpected diagnostic filename %s.',name)
        path = [group.Name '/' name];
        bytes = h5read(filename,path);
        assert(isa(bytes,'uint8') && strcmp(alignment_sha256(bytes(:)),h5readatt(filename,path,'sha256')), ...
            'extract_alignment_diagnostics:Checksum','Checksum mismatch for %s.',name)
        names(end+1,1) = string(name); %#ok<AGROW>
        payloads{end+1} = bytes; %#ok<AGROW>
    end
end
assert(~isempty(names) && numel(unique(lower(names)))==numel(names), ...
    'extract_alignment_diagnostics:Name','Missing or duplicate diagnostic filenames.')
paths = fullfile(output_dir,names);
[ok,message,id] = mkdir(output_dir);
assert(ok && isempty(id),'extract_alignment_diagnostics:Destination', ...
    'Cannot create a new output directory. %s',message)
for k = 1:numel(paths)
    [fid,message] = fopen(paths(k),'wb');
    assert(fid >= 0,'extract_alignment_diagnostics:Write','Cannot open %s. %s',paths(k),message)
    cleanup = onCleanup(@() fclose(fid));
    count = fwrite(fid,payloads{k},'uint8');
    clear cleanup
    assert(count==numel(payloads{k}),'extract_alignment_diagnostics:Write', ...
        'Incomplete write of %s.',paths(k))
end
end

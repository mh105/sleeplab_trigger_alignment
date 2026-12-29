function write_alignment_diagnostics(folder,subject,stamp,output_file,stage)
% Pack one run's physiology and range reports without modifying the originals.
% Store a queryable copy of each CSV and the exact bytes of all attachments.
% The caller owns the source files. Publish only after successful readback.
arguments
    folder (1,:) char
    subject (1,:) char
    stamp (1,:) char
    output_file (1,:) char
    stage (1,:) char {mustBeMember(stage,{'complete','partial'})}
end
assert(~isempty(regexp(subject,'^[A-Za-z0-9][A-Za-z0-9_-]*$','once')) && ...
    ~isempty(regexp(stamp,'^\d{8}_\d{6}$','once')), ...
    'alignment:DiagnosticName','Invalid subject or run identifier.')
assert(~isfile(output_file) && ~isfolder(output_file),'alignment:DiagnosticExists', ...
    'Refusing to overwrite %s.',output_file)
prefix = [subject '_physiology_' stamp];
range = [subject '_usable_range_' stamp '.csv'];
names = {dir(fullfile(folder,[prefix '*'])).name};
pattern = ['^' prefix '(_[a-zA-Z0-9_]+)?\.(csv|mat)$'];
names = names(~cellfun('isempty',regexp(names,pattern,'once')));
if isfile(fullfile(folder,range)), names{end+1} = range; end
assert(~isempty(names),'alignment:NoDiagnostics','No matching reports for %s.',prefix)

% Use the destination filesystem so publication is a rename. An interrupted
% write cannot leave an incomplete file with the final name.
dest = fileparts(output_file);
if isempty(dest), dest = pwd; end
tmp = [tempname(dest) '.h5'];
fid = H5F.create(tmp,'H5F_ACC_EXCL','H5P_DEFAULT','H5P_DEFAULT');
discard = onCleanup(@() remove_temp(tmp));
% Keep the HDF5 metadata cache open across small column writes.
close_file = onCleanup(@() H5F.close(fid));
h5writeatt(tmp,'/','schema_version',uint32(1))
h5writeatt(tmp,'/','subject',subject)
h5writeatt(tmp,'/','run',stamp)
h5writeatt(tmp,'/','stage',stage)
attachments = cell(size(names));
for k = 1:numel(names)
    name = names{k};
    path = fullfile(folder,name);
    bytes = read_bytes(path);
    if endsWith(name,'.csv')
        attachment = ['/source_csv/' name];
        group = table_group(name,prefix,range);
        store_table(tmp,group,path,bytes,name)
    else
        attachment = ['/matlab/' name];
    end
    store_vector(tmp,attachment,bytes)
    h5writeatt(tmp,attachment,'sha256',alignment_sha256(bytes))
    attachments{k} = attachment;
end
clear close_file
% Reopen the file and check against the original on disk before any cleanup.
for k = 1:numel(names)
    bytes = read_bytes(fullfile(folder,names{k}));
    assert(isequal(bytes,h5read(tmp,attachments{k})) && ...
        strcmp(h5readatt(tmp,attachments{k},'sha256'),alignment_sha256(bytes)), ...
        'alignment:DiagnosticReadback','Failed to verify %s.',names{k})
end
% Files.move without REPLACE_EXISTING also guards against a concurrent run.
java.nio.file.Files.move(java.io.File(tmp).toPath(), ...
    java.io.File(output_file).toPath(),javaArray('java.nio.file.CopyOption',0));
end

function remove_temp(path)
if isfile(path), delete(path), end
end

function bytes = read_bytes(path)
id = fopen(path,'rb');
assert(id>=0,'alignment:DiagnosticRead','Cannot open %s.',path)
close_file = onCleanup(@() fclose(id));
bytes = fread(id,Inf,'*uint8');
assert(~isempty(bytes) && numel(bytes)==dir(path).bytes, ...
    'alignment:DiagnosticRead','Empty or unreadable report %s.',path)
end

function group = table_group(name,prefix,range)
if strcmp(name,range)
    group = '/usable_range';
    return
end
suffix = name(numel(prefix)+2:end-4);
segment = regexp(suffix,'^seg\d+(?=_|$)','match','once');
if isempty(segment)
    group = ['/recording/' suffix];
else
    label = suffix(numel(segment)+2:end);
    if isempty(label), label = 'windows'; end
    group = ['/segments/' segment(4:end) '/' label];
end
end

function store_table(file,group,path,bytes,name)
% Read every column as text first. Inferred types from only the first rows
% can lose later labels, or convert times to dates. Writetable headers here
% are ASCII identifiers, with a possible UTF-8 BOM.
last = find(bytes==10 | bytes==13,1);
if isempty(last), last = numel(bytes)+1; end
start = 1 + 3*isequal(bytes(1:min(3,end)),uint8([239;187;191]));
cols = strsplit(char(bytes(start:last-1).'),',','CollapseDelimiters',false);
assert(all(cellfun(@isvarname,cols)) && numel(unique(cols))==numel(cols), ...
    'alignment:DiagnosticHeader','Invalid CSV header in %s.',name)
opts = delimitedTextImportOptions('NumVariables',numel(cols),'Delimiter',',', ...
    'DataLines',[2 Inf],'VariableNames',cols,'VariableTypes',repmat("string",1,numel(cols)), ...
    'ExtraColumnsRule','error','Encoding','UTF-8');
opts = setvaropts(opts,cols,'WhitespaceRule','preserve');
t = readtable(path,opts);
for j = 1:numel(cols)
    column = cols{j};
    values = t.(column);
    values(ismissing(values)) = "";
    [values,kind] = column_type(values,group,column);
    dst = [group '/' column];
    if isempty(values)
        store_empty(file,group,dst,kind)
    elseif strcmp(kind,'number')
        store_vector(file,dst,values)
    else
        store_text(file,group,dst,values)
    end
    h5writeatt(file,dst,'kind',kind)
    t.(column) = values;
end
h5writeatt(file,group,'rows',uint64(height(t)))
h5writeatt(file,group,'column_order',jsonencode(cols))
h5writeatt(file,group,'source_file',name)
assert(isequaln(t,read_alignment_diagnostics(file,group)), ...
    'alignment:DiagnosticReadback','Column readback failed for %s.',name)
end

function [values,kind] = column_type(values,group,column)
% With no interruption candidates there are headers but no rows to infer from.
if isempty(values)
    labels = {'pair','status','amplifier_status','marker_suggests', ...
        'sign_suggests','suspected_system'};
    numeric = endsWith(group,'/interruptions') && ~ismember(column,labels);
else
    numeric = all(~cellfun('isempty',regexp(cellstr(values), ...
        '^[+-]?(?:(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?|Inf|NaN)$','once')));
end
if numeric
    kind = 'number';
    values = str2double(values);
else
    kind = 'text';
end
end

function store_vector(file,dst,v)
opts = {};
if numel(v)>80
    opts = {'ChunkSize',min(numel(v),32768),'Shuffle',true,'Deflate',5};
end
h5create(file,dst,numel(v),'Datatype',class(v),opts{:})
h5write(file,dst,v)
end

function store_text(file,group,dst,v)
% Long columns of repeated ASCII labels compress well as fixed-width
% strings. Keep Unicode and significant trailing whitespace variable-width.
chars = char(v);
if numel(v)>30 && all(chars(:)<128) && all(v==deblank(v))
    width = max(1,size(chars,2));
    chars = [chars repmat(' ',numel(v),width-size(chars,2))];
    for j=1:numel(v)
        chars(j,strlength(v(j))+1:end) = char(0);
    end
    % The first column may itself be text. Ensure its parent exists.
    ensure_group(file,group)
    f = H5F.open(file,'H5F_ACC_RDWR','H5P_DEFAULT');
    close_file = onCleanup(@() H5F.close(f));
    type = H5T.copy('H5T_C_S1');
    close_type = onCleanup(@() H5T.close(type));
    H5T.set_size(type,width)
    H5T.set_strpad(type,'H5T_STR_NULLPAD')
    space = H5S.create_simple(1,numel(v),[]);
    close_space = onCleanup(@() H5S.close(space));
    props = H5P.create('H5P_DATASET_CREATE');
    close_props = onCleanup(@() H5P.close(props));
    H5P.set_chunk(props,min(numel(v),4096))
    H5P.set_shuffle(props)
    H5P.set_deflate(props,5)
    dataset = H5D.create(f,dst,type,space,props);
    close_dataset = onCleanup(@() H5D.close(dataset));
    H5D.write(dataset,type,'H5S_ALL','H5S_ALL','H5P_DEFAULT',chars.')
    clear close_dataset close_props close_space close_type close_file
    storage = 'fixed';
else
    h5create(file,dst,numel(v),'Datatype','string')
    h5write(file,dst,v)
    storage = 'variable';
end
h5writeatt(file,dst,'storage',storage)
end

function store_empty(file,group,dst,kind)
ensure_group(file,group)
f = H5F.open(file,'H5F_ACC_RDWR','H5P_DEFAULT');
close_file = onCleanup(@() H5F.close(f));
space = H5S.create_simple(1,0,[]);
close_space = onCleanup(@() H5S.close(space));
type = 'H5T_NATIVE_DOUBLE';
if strcmp(kind,'text'), type = 'H5T_C_S1'; end
d = H5D.create(f,dst,type,space,'H5P_DEFAULT');
H5D.close(d)
end

function ensure_group(file,group)
f = H5F.open(file,'H5F_ACC_RDWR','H5P_DEFAULT');
close_file = onCleanup(@() H5F.close(f));
parts = strsplit(group(2:end),'/');
parent = '';
for j = 1:numel(parts)
    parent = [parent '/' parts{j}]; %#ok<AGROW>
    if ~H5L.exists(f,parent,'H5P_DEFAULT')
        g = H5G.create(f,parent,'H5P_DEFAULT','H5P_DEFAULT','H5P_DEFAULT');
        H5G.close(g)
    end
end
end

function report = read_alignment_diagnostics(filename,group)
% Read one diagnostic table, retaining its column order and empty schema.
% Example: windows = read_alignment_diagnostics(file,'/recording/windows')
% For just one column, use h5read(file,'/recording/windows/delay_sec').

assert(isequal(double(h5readatt(filename,'/','schema_version')),1), ...
    'read_alignment_diagnostics:Schema','Unsupported diagnostics schema.')
group = char(strip(string(group),'both','/'));
group = ['/' group];
n = double(h5readatt(filename,group,'rows'));
order = jsondecode(h5readatt(filename,group,'column_order'));
names = cellstr(string(order));
info = h5info(filename,group);
assert(isscalar(n) && isfinite(n) && n >= 0 && n == floor(n) && ...
    ~isempty(names) && isequal(sort(names(:).'),sort({info.Datasets.Name})), ...
    'read_alignment_diagnostics:Table','Invalid table metadata at %s.',group)

columns = cell(1,numel(names));
for j = 1:numel(names)
    path = [group '/' names{j}];
    kind = string(h5readatt(filename,path,'kind'));
    if kind == "number"
        if n == 0
            values = zeros(0,1);
        else
            values = h5read(filename,path);
            assert(isnumeric(values),'read_alignment_diagnostics:Type', ...
                'Expected a numeric column at %s.',path)
        end
    elseif kind == "text"
        if n == 0
            values = strings(0,1);
        else
            values = string(h5read(filename,path));
            if strcmp(h5readatt(filename,path,'storage'),'fixed')
                % Only fixed-width labels carry padding. Variable-width
                % strings can have significant trailing whitespace.
                values = deblank(values);
            end
        end
    else
        error('read_alignment_diagnostics:Type','Unknown column type at %s.',path)
    end
    assert(numel(values)==n,'read_alignment_diagnostics:Length', ...
        'Expected %d rows at %s.',n,path)
    columns{j} = values(:);
end
report = table(columns{:},'VariableNames',names);
end

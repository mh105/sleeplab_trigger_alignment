function verify_acquisition_dates(fn_cnt, fn_edf)
%VERIFY_ACQUISITION_DATES Require the same local start date on both systems.
% Read only metadata. The ANT eepv4_read_info interface omits the start date.
cnt_date = read_cnt_date(fn_cnt);
edf_date = read_edf_date(fn_edf);
fprintf('Acquisition dates (CNT, EDF): %s, %s\n', cnt_date, edf_date)
if ~strcmp(cnt_date, edf_date)
    error('verify_acquisition_dates:DateMismatch', ...
        ['HD-EEG %s started on %s, but clinical EDF %s started on %s. ' ...
         'Check the recording nights and _bad filenames before aligning.'], ...
        fn_cnt, cnt_date, fn_edf, edf_date)
end
end

function date = read_edf_date(filename)
fid = open_recording(filename);
cleanup = onCleanup(@() fclose(fid));
% EDF fixed header bytes 169-176, with the EDF year window 1985-2084.
if fseek(fid, 168, 'bof') ~= 0
    error('verify_acquisition_dates:InvalidEDFDate', 'Cannot read EDF header in %s.', filename)
end
raw = fread(fid, 8, 'uint8=>char').';
if isempty(regexp(raw, '^\d{2}\.\d{2}\.\d{2}$', 'once'))
    error('verify_acquisition_dates:InvalidEDFDate', ...
        'Missing or malformed EDF recording start date in %s.', filename)
end
try
    start = datetime(raw, 'InputFormat', 'dd.MM.yy', 'PivotYear', 1985);
catch
    error('verify_acquisition_dates:InvalidEDFDate', ...
        'Invalid EDF recording start date "%s" in %s.', raw, filename)
end
date = char(start, 'yyyy-MM-dd');
end

function date = read_cnt_date(filename)
fid = open_recording(filename);
cleanup = onCleanup(@() fclose(fid));
fseek(fid, 0, 'eof');
file_size = ftell(fid);
frewind(fid)
% ANT CNT stores top-level chunks with even-byte padding. Skip the entire
% signal LIST using the declared length, which can exceed 4 GiB in RF64.
switch fread(fid, 4, 'uint8=>char').'
    case 'RF64'
        size_type = 'uint64';
    case 'RIFF'
        size_type = 'uint32';
    otherwise
        error('verify_acquisition_dates:InvalidCNT', ...
            'Expected an ANT RF64 or RIFF recording in %s.', filename)
end
parent_size = fread(fid, 1, size_type);
parent_end = ftell(fid) + parent_size;
if isempty(parent_size) || parent_end > file_size || ...
        ~strcmp(fread(fid, 4, 'uint8=>char').', 'CNT ')
    error('verify_acquisition_dates:InvalidCNT', 'Invalid CNT header in %s.', filename)
end
while ftell(fid) < parent_end
    tag = fread(fid, 4, 'uint8=>char').';
    count = fread(fid, 1, size_type);
    if isempty(count) || count > parent_end - ftell(fid)
        error('verify_acquisition_dates:InvalidCNT', 'Invalid CNT chunk in %s.', filename)
    end
    if strcmp(tag, 'info')
        % Limit reads even if a corrupt chunk length points into signal data.
        if count > 1024 * 1024
            error('verify_acquisition_dates:InvalidCNT', 'Oversized CNT info in %s.', filename)
        end
        info = fread(fid, count, 'uint8=>char').';
        serial = info_number(info, 'StartDate', filename);
        fraction = info_number(info, 'StartFraction', filename);
        if serial <= 0 || fraction < 0 || fraction >= 1
            error('verify_acquisition_dates:InvalidCNTDate', ...
                'Invalid CNT start time in %s.', filename)
        end
        % ANT uses Excel serial days plus a separate fraction of a second.
        start = datetime(serial, 'ConvertFrom', 'excel') + seconds(fraction);
        date = char(start, 'yyyy-MM-dd');
        return
    end
    if fseek(fid, count + mod(count, 2), 'cof') ~= 0
        error('verify_acquisition_dates:InvalidCNT', 'Cannot seek in %s.', filename)
    end
end
error('verify_acquisition_dates:InvalidCNTDate', 'Missing CNT info chunk in %s.', filename)
end

function value = info_number(info, field, filename)
tokens = regexp(info, ['(?m)^\[' field '\][ \t]*\r?\n([^\r\n]*)'], 'tokens');
if isscalar(tokens)
    value = str2double(tokens{1}{1});
    if isreal(value) && isfinite(value)
        return
    end
end
error('verify_acquisition_dates:InvalidCNTDate', ...
    'Missing, ambiguous or invalid CNT %s in %s.', field, filename)
end

function fid = open_recording(filename)
[fid, message] = fopen(filename, 'rb', 'ieee-le');
if fid < 0
    error('verify_acquisition_dates:OpenFailed', ...
        'Cannot check the acquisition date of %s. %s', filename, message)
end
end

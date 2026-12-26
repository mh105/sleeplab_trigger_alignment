function [codes,episodes] = ecg_position_windows(windows,segments,edf,header,signal_headers,signals,widths)
%ECG_POSITION_WINDOWS Label whole physiology windows on the native EDF clock.
% Keep native codes, including zero. NaN in both columns means unavailable.
% Episode IDs identify uninterrupted runs, independent of ECG acceptance.
codes = nan(height(windows),1);
episodes = codes;
if isempty(windows) || ~isstruct(signal_headers) || ~iscell(signals) || ...
        ~all(isfield(signal_headers,{'signal_labels','samples_in_record'})) || ...
        ~isfield(header,'data_record_duration')
    return
end
labels = {signal_headers.signal_labels};
text = cellfun(@(x) (ischar(x) && isrow(x)) || (isstring(x) && isscalar(x)),labels);
labels(~text) = {''};
i = find(ismember(lower(strtrim(string(labels))),["pos.","pos","position"]));
if ~isscalar(i) || i>numel(signals), return, end
x = signals{i};
n = signal_headers(i).samples_in_record;
record = header.data_record_duration;
positive = @(v) isnumeric(v) && isreal(v) && isscalar(v) && isfinite(v) && v>0;
if ~isnumeric(x) || ~isreal(x) || ~isvector(x) || isempty(x) || ...
        ~positive(n) || n~=fix(n) || ~positive(record)
    return
end
rate = double(n)/double(record);
if ~positive(rate) || abs(numel(x)-numel(edf.DC_trace)/edf.trigger_Fs*rate)>1e-6
    return
end
if nargin<7 || isempty(widths), widths = 60; end
if isscalar(widths), widths = repmat(widths,height(segments),1); end
widths = widths(:);

% All pairs at a center share one scan. Avoid building a full-night list
% of transitions if the optional position channel is noisy.
[key,~,row] = unique([windows.segment windows.local_sec],'rows');
s = key(:,1);
half = widths(s)/2;
origin = (double(segments.edf_start_sample(s))-1)/edf.trigger_Fs;
left = origin+key(:,2)-half;
right = origin+key(:,2)+half;
valid = key(:,2)>=half;
if ismember('edf_duration_sec',segments.Properties.VariableNames)
    valid = valid & key(:,2)+half<=segments.edf_duration_sec(s);
end
era = zeros(size(s));
if isfield(edf,'clinical_outages_sec')
    for gap = edf.clinical_outages_sec.'
        valid = valid & (right<=gap(1) | left>=gap(2));
        era = era+(left>=gap(2));
    end
end
% Each native sample holds until the next. Include the code already in
% effect at the left edge and exclude a change exactly at the right edge.
first = floor(left*rate)+1;
last = ceil(right*rate);
state = nan(size(s));
run = state;
id = 0;
for k = find(valid & first>=1 & last<=numel(x)).'
    value = double(x(first(k)));
    if ~isfinite(value) || any(x(first(k):last(k))~=value), continue, end
    % Check unmeasured time too. A brief turn or a missing sample there
    % separates episodes even when the next observed code is identical.
    if k==1 || s(k)~=s(k-1) || era(k)~=era(k-1) || state(k-1)~=value || ...
            any(x(last(k-1)+1:first(k)-1)~=value)
        id = id+1;
    end
    state(k) = value;
    run(k) = id;
end
codes(:) = state(row);
episodes(:) = run(row);
end

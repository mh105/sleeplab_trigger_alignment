function seconds = physiology_window_seconds(segments)
%PHYSIOLOGY_WINDOW_SECONDS Use shorter measurements on short segments.
% Choose the window length once from full duration, before screening.
% Below 25 full minutes plus filter padding, use 30-second windows.
seconds = 60*ones(height(segments),1);
if ismember('edf_duration_sec',segments.Properties.VariableNames)
    seconds(segments.edf_duration_sec < 25*60+6) = 30;
end
end

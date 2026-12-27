function probes = label_gap_positions(probes,fit,segments,edf,header,meta,signals)
%LABEL_GAP_POSITIONS Use the exact native interval of each fine ECG window.
% Gaps and changes of position receive no inferred bias. These brief
% observations verify coverage only and never participate in calibration.
estimates = fit.ecg_position.estimates;
for k = 1:numel(probes)
    p = probes{k};
    s = p.candidate.segment;
    if p.status~="review", continue, end
    for width = [10 20]
        key = "windows"+width;
        if ~isfield(p,key) || isempty(p.(key)), continue, end
        b = p.(key);
        centers = table(repmat(s,height(b),1),b.time_sec,'VariableNames',{'segment','local_sec'});
        codes = ecg_position_windows(centers,segments,edf,header,meta,signals,width);
        b.position_bias_sec = zeros(height(b),1);
        for j = find(estimates.segment==s)'
            use = b.pair=="ECG" & codes==estimates.code(j);
            b.position_bias_sec(use) = estimates.bias_ms(j)/1000;
        end
        probes{k}.(key) = b;
    end
end
end

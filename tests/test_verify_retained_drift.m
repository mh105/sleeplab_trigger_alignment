function tests = test_verify_retained_drift
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testContinuousOnlyAndNoConflictWaiver(testCase)
[p,w,clock] = fixture();
stop = 'fit_physiology_alignment:UnresolvedChange';
verifyError(testCase,@()fit_recording_drift(w,clock,p,"leading"),stop)
verifyError(testCase,@()fit_recording_drift(w,clock,p),stop)
[fit,out] = fit_recording_drift(w,clock,p,"continuous");
verifyEqual(testCase,out{1}.status,"retained")
verifyEmpty(testCase,fit.zones)
p{1}.allow_retention = false;
verifyError(testCase,@()fit_recording_drift(w,clock,p,"continuous"),stop)
end

function testMatchedLocalWindowsAndDelivery(testCase)
[p,w,~,fit,a] = fixture();
[p,issue] = verify_retained_drift(p,w,fit);
verifyEmpty(testCase,issue)
verifyEqual(testCase,p{1}.retention.count,[5 6 5])
verifyEqual(testCase,p{1}.retention.max_abs_sec,.006,'AbsTol',1e-10)
[out,issue] = verify_retained_drift(p,w,fit,a);
verifyEmpty(testCase,issue)
verifyEqual(testCase,out{1}.retention_delivery.flank_sec,[.012 .012],'AbsTol',1e-10)
% Flank contrast alone can fail, even with all peaks under 15 ms.
a.delay_sec = .009*sign(a.delay_sec);
[~,issue] = verify_retained_drift(p,w,fit,a);
verifyEqual(testCase,issue.identifier,'fit_physiology_alignment:UnresolvedChange')
end

function testFailedPrecheckReturnsDiagnosticsButNoTiming(testCase)
[p,w,clock] = fixture();
w.status(ismember(w.time_sec,[8850 8910 8970])) = "weak";
verifyError(testCase,@()fit_recording_drift(w,clock,p,"continuous"), ...
    'fit_physiology_alignment:UnresolvedChange')
[fit,p,issue] = fit_recording_drift(w,clock,p,"continuous");
verifyEmpty(testCase,fit)
verifyEqual(testCase,p{1}.status,"review")
verifyEqual(testCase,p{1}.retention.max_gap_sec,240)
verifySubstring(testCase,issue.message,'240')
end

function testGapAndPolarity(testCase)
[p,w,~,fit,a] = fixture();
[p,issue] = verify_retained_drift(p,w,fit);
verifyEmpty(testCase,issue)
t = a.local_sec-p{1}.candidate.center_sec;
a.peak_r(t>=-150 & t<=-90) = -1;
[out,issue] = verify_retained_drift(p,w,fit,a);
verifyEmpty(testCase,issue)
verifyEqual(testCase,out{1}.retention_delivery.max_gap_sec,180)
a.status(t==-30) = "unconfirmed";
[out,issue] = verify_retained_drift(p,w,fit,a);
verifyEqual(testCase,out{1}.retention_delivery.max_gap_sec,240)
verifySubstring(testCase,issue.message,'240')
end

function testInsufficientConfirmationAndMissingFlank(testCase)
[p,w,~,fit,a] = fixture();
[out,~] = verify_retained_drift(p,w,fit);
t = a.local_sec-p{1}.candidate.center_sec;
a.status(ismember(t,[-390 -90 90 390])) = "weak";
[result,issue] = verify_retained_drift(out,w,fit,a);
verifyEqual(testCase,result{1}.retention_delivery.count,[4 4 4])
verifyNotEmpty(testCase,issue)
w.status(t>200) = "bad signal";
[~,issue] = verify_retained_drift(p,w,fit);
verifyNotEmpty(testCase,issue)
end

function testAnyProposingSignalAndBothResidualLimits(testCase)
[p,w,~,fit,a] = fixture();
z = p{1}.candidate;
p{1}.contrasts = [z;z];
p{1}.contrasts.pair(2) = "ECG";
[~,issue] = verify_retained_drift(p,w,fit);
verifyNotEmpty(testCase,issue)
p{1} = rmfield(p{1},'contrasts');
p{1}.candidate.contrast_sec = -.0151;
[~,issue] = verify_retained_drift(p,w,fit);
verifyNotEmpty(testCase,issue)
p{1}.candidate.contrast_sec = -.015;
[out,issue] = verify_retained_drift(p,w,fit);
verifyEmpty(testCase,issue)
idx = w.local_sec==3030;
a.delay_sec(idx) = .0151;
[~,issue] = verify_retained_drift(out,w,fit,a);
verifyNotEmpty(testCase,issue)
w.delay_sec(idx) = w.delay_sec(idx)-.03;
[~,issue] = verify_retained_drift(p,w,fit);
verifyNotEmpty(testCase,issue)
end

function testShortCoverageKeepsOrdinaryFitAndRechecksAfterDelivery(testCase)
[p,w,clock,fit,a] = gap_fixture();
[ordinary,~,failure] = fit_recording_drift(w,clock,{},"continuous");
verifyEmpty(testCase,failure)
[actual,~,failure] = fit_recording_drift(w,clock,p,"continuous");
verifyEmpty(testCase,failure)
verifyEqual(testCase,actual,ordinary)
verifyError(testCase,@()fit_recording_drift(w,clock,p,"leading"), ...
    'fit_physiology_alignment:UnresolvedChange')
[p,issue] = verify_retained_drift(p,w,fit);
verifyEmpty(testCase,issue)
q = p{1}.retention;
verifyEqual(testCase,q.count,[5 3 5])
verifyEqual(testCase,q.max_gap_sec,240)
verifyEqual(testCase,q.gap.anchors_sec,[2790 3030])
verifyEqual(testCase,q.gap.windows.before_sec,.003*ones(4,1),'AbsTol',1e-10)
[out,issue] = verify_retained_drift(p,w,fit,a);
verifyEmpty(testCase,issue)
g = out{1}.retention_delivery.gap;
verifyEqual(testCase,g.max_spacing_sec,105)
verifyEqual(testCase,g.windows.time_sec(g.windows.selected),2790+[55;85;190])
verifyEqual(testCase,g.windows.width_sec(g.windows.selected),[10;10;20])
end

function testPaddingAndSpacing(testCase)
[p,w,~,fit] = gap_fixture();
% Discard a fourth window, then vary the remaining centers.
p{1}.windows10.status(3) = "weak";
for dt = [40 85 190;55 70 190;55 85 195;55 85 115;125 145 190;45 65 190]'
    p{1}.windows10.time_sec(1:2) = 2790+dt(1:2);
    p{1}.windows20.time_sec = 2790+dt(3);
    [~,issue] = verify_retained_drift(p,w,fit);
    verifyNotEmpty(testCase,issue)
end
% The nearest-to-left triple need not be the best one. Include a window
% overlapping the second one and require exactly 120 s on the best path.
p{1}.windows10.status(3) = "accepted";
p{1}.windows10.time_sec = 2790+[45;65;74];
p{1}.windows20.time_sec = 2790+194;
[o,issue] = verify_retained_drift(p,w,fit);
verifyEmpty(testCase,issue)
verifyEqual(testCase,o{1}.retention.gap.max_spacing_sec,120)
end

function testMastoidShortGapUsesSamePairOnDelivery(testCase)
[p,w,~,fit,a] = gap_fixture();
w.pair(:) = "Mastoid";
a.pair(:) = "Mastoid";
p{1}.candidate.pair = "Mastoid";
p{1}.polarity = 0; % The ECG vote has no bearing on a mastoid proposal.
for field = ["windows10" "windows20" "after10" "after20"]
    p{1}.(field).pair(:) = "Mastoid";
end
[p,issue] = verify_retained_drift(p,w,fit);
verifyEmpty(testCase,issue)
[out,issue] = verify_retained_drift(p,w,fit,a);
verifyEmpty(testCase,issue)
verifyEqual(testCase,out{1}.retention_delivery.pair,"Mastoid")
p{1}.after20.pair(:) = "ECG";
verifyError(testCase,@()verify_retained_drift(p,w,fit,a), ...
    'verify_retained_drift:WindowMismatch')
end

function testShortECGPredictionsRequireActiveRefit(testCase)
[p,w,~,fit,a] = gap_fixture();
w.pair(:) = "ECG";
a.pair(:) = "ECG";
p{1}.candidate.pair = "ECG";
p{1}.polarity = 1;
for field = ["windows10" "windows20" "after10" "after20"]
    p{1}.(field).pair(:) = "ECG";
    p{1}.(field).delay_sec = p{1}.(field).delay_sec+.016;
    p{1}.(field).position_bias_sec = repmat(.016,height(p{1}.(field)),1);
end
% Replaying the original fit must ignore labels saved with the final fit.
[~,issue] = verify_retained_drift(p,w,fit);
verifyNotEmpty(testCase,issue)
fit.reference = "ECG";
fit.ecg_position.active = true;
fit.ecg_position.refit = true;
fit.ecg_position.windows = w(:,{'segment','time_sec'});
fit.ecg_position.windows.code = 3*ones(height(w),1);
fit.ecg_position.windows.expected_sec = zeros(height(w),1);
[p,issue] = verify_retained_drift(p,w,fit);
verifyEmpty(testCase,issue)
[~,issue] = verify_retained_drift(p,w,fit,a);
verifyEmpty(testCase,issue)
p{1}.after10.delay_sec(1) = .04;
[~,issue] = verify_retained_drift(p,w,fit,a);
verifyNotEmpty(testCase,issue)
end

function testShortVetoAndConfirmation(testCase)
[p,w,~,fit,a] = gap_fixture();
% Even an unselected reliable measurement can veto the fallback.
bad = p;
bad{1}.windows10.delay_sec(3) = bad{1}.windows10.delay_sec(3)+.02;
[~,issue] = verify_retained_drift(bad,w,fit);
verifyNotEmpty(testCase,issue)
[p,~] = verify_retained_drift(p,w,fit);
for k = 1:5
    bad = p;
    switch k
        case 1
            bad{1}.after10.status(3) = "accepted";
            bad{1}.after10.delay_sec(3) = -.016;
        case 2
            bad{1}.after20.peak_r = -1;
        case 3
            bad{1}.after10.status(2) = "weak";
        case 4
            bad{1} = rmfield(bad{1},'after10');
        case 5
            bad{1}.after10.delay_sec(2) = NaN;
    end
    [~,issue] = verify_retained_drift(bad,w,fit,a);
    verifyNotEmpty(testCase,issue)
end
bad = p;
bad{1}.after20.time_sec = bad{1}.after20.time_sec+1;
verifyError(testCase,@()verify_retained_drift(bad,w,fit,a), ...
    'verify_retained_drift:WindowMismatch')
end

function testNoNewGapOrWrongPairOrRegularCountWaiver(testCase)
[p,w,~,fit,a] = gap_fixture();
all_good = w;
all_good.status(:) = "accepted";
[out,~] = verify_retained_drift(p,all_good,fit);
a.status = w.status;
[~,issue] = verify_retained_drift(out,all_good,fit,a);
verifyNotEmpty(testCase,issue)
bad = p;
bad{1}.windows10.status(3) = "weak";
bad{1}.windows20.pair = "EOG_bipolar";
[~,issue] = verify_retained_drift(bad,w,fit);
verifyNotEmpty(testCase,issue)
w.status(w.time_sec==9150) = "weak"; % only two central windows left
[~,issue] = verify_retained_drift(p,w,fit);
verifySubstring(testCase,issue.message,'Insufficient')
end

function testMultipleOrExcessiveGaps(testCase)
[p,w,~,fit] = gap_fixture();
w.status(w.time_sec==8790) = "weak";
[~,issue] = verify_retained_drift(p,w,fit);
verifySubstring(testCase,issue.message,'300')
t = (2535:30:3465)';
w = w(1:numel(t),:);
w.local_sec = t;
w.segment(:) = 2;
w.time_sec = 6000+t;
w.delay_sec = physiology_delay(fit,w.time_sec);
w.status((t>2595 & t<2805) | (t>3195 & t<3405)) = "weak";
p{1}.regular_width_sec = 30;
[~,issue] = verify_retained_drift(p,w,fit);
verifySubstring(testCase,issue.message,'Multiple')
end

function [p,w,clock,fit,a] = gap_fixture()
[p,w,clock,fit,a] = fixture();
w.status(ismember(w.time_sec,[8850 8910 8970])) = "weak";
p{1}.regular_width_sec = 60;
for width = [10 20]
    time_sec = 2790+[55;85;145];
    if width==20, time_sec = 2790+190; end
    delay_sec = physiology_delay(fit,6000+time_sec)+.003;
    peak_r = ones(size(time_sec));
    pair = repmat("EOG_M2",size(time_sec));
    status = repmat("accepted",size(time_sec));
    b = table(time_sec,delay_sec,peak_r,pair,status);
    p{1}.("windows"+width) = b;
    b.delay_sec(:) = .004;
    if width==10, b.status(3) = "ambiguous"; end
    p{1}.("after"+width) = b;
end
end

function [probes,w,clock,fit,a] = fixture()
c = table(2,"EOG_M2",3000,.012,'VariableNames', ...
    {'segment','pair','center_sec','contrast_sec'});
probes = {struct('candidate',c,'status',"review",'reason',"Unstable local fit", ...
    'allow_retention',true)};
fit = struct('offset_sec',.35,'drift_sec_per_sec',1e-5);
clock = struct('start_sec',[0;6000],'duration_sec',12000,'usable_sec',[0 12000]);
time_sec = (30:60:11970)';
segment = 1+(time_sec>=6000);
local_sec = time_sec-clock.start_sec(segment);
delay_sec = physiology_delay(fit,time_sec);
pair = repmat("EOG_M2",size(time_sec));
peak_r = ones(size(time_sec));
status = repmat("accepted",size(time_sec));
w = table(segment,time_sec,local_sec,pair,peak_r,delay_sec,status);
a = w;
a.delay_sec = .006*sign(local_sec-3000).*(abs(local_sec-3000)<480 & segment==2);
w.delay_sec = w.delay_sec+a.delay_sec;
end

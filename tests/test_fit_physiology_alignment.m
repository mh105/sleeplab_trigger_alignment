function tests = test_fit_physiology_alignment
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testSeparateFitsWithMissingAndSpuriousPeaks(testCase)
eog = observations("EOG_M2",0.571,0.038);
ecg = observations("ECG",0.575,0.036);
ecg.status(1:3:end) = "weak";
eog.delay_sec([11 71]) = -0.5;
fit = fit_physiology_alignment([eog;ecg],6000,1);
verifyEqual(testCase,fit.reference,"EOG_M2")
verifyEqual(testCase,fit.support,["EOG_M2","ECG"])
verifyEqual(testCase,fit.offset_sec,0.571,'AbsTol',1e-10)
verifyEqual(testCase,fit.drift_sec_per_sec,0.038/6000,'AbsTol',1e-12)
end

function testFallbackAndTightlyBoundedZeroDrift(testCase)
ecg = observations("ECG",-0.29,0);
ecg.delay_sec = ecg.delay_sec + 0.001*(-1).^(1:100)';
fit = fit_physiology_alignment(ecg,6000,2);
verifyEqual(testCase,fit.reference,"ECG")
verifyEqual(testCase,fit.offset_sec,-0.29,'AbsTol',1e-10)
verifyEqual(testCase,fit.drift_sec_per_sec,0)
eye = observations("EOG_bipolar",-0.28,-0.02);
fit = fit_physiology_alignment(eye,6000,2);
verifyEqual(testCase,fit.reference,"EOG_bipolar")
verifyEqual(testCase,fit.drift_sec_per_sec,-0.02/6000,'AbsTol',1e-12)
fit = fit_physiology_alignment([eye;observations("ECG",-0.28,-0.02)],6000,2);
verifyEqual(testCase,fit.reference,"ECG")
end

function testEarlyEvidenceNeedsExplicitShorterRange(testCase)
w = observations("ECG",-0.285,0.023);
w = w(2:99,:);
verifyError(testCase,@()fit_physiology_alignment(w,32400,1), ...
    'fit_physiology_alignment:InsufficientCoverage')
fit = fit_physiology_alignment(w,32400,1,[0 6000]);
verifyEqual(testCase,fit.usable_sec,[0 6000])
verifyEqual(testCase,fit.populated_bins(3),10)
verifyEqual(testCase,fit.offset_sec,-0.285,'AbsTol',1e-10)
verifyEqual(testCase,fit.drift_sec_per_sec,0.023/6000,'AbsTol',1e-12)
verifyError(testCase,@()fit_physiology_alignment(w(1:75,:),32400,1,[0 6000]), ...
    'fit_physiology_alignment:InsufficientCoverage')
end

function testNonzeroUsableStartPreservesSegmentClock(testCase)
w = observations("ECG",-0.285,0.023);
w = w(2:99,:);
range = [7500 13500];
w.time_sec = w.time_sec + range(1);
fit = fit_physiology_alignment(w,32400,1,range);
verifyEqual(testCase,fit.pair_models_sec(3,:),[-0.285 0.023],'AbsTol',1e-10)
verifyEqual(testCase,fit.offset_sec,-0.285-0.023*7500/6000,'AbsTol',1e-10)
verifyEqual(testCase,fit.offset_sec+fit.drift_sec_per_sec*range, ...
    [-0.285 -0.262],'AbsTol',1e-10)
end

function testInvalidUsableIntervalOrUnrestrictedWindows(testCase)
w = observations("ECG",0.2,0.03);
for bad = {[-1 6000],[1 1],[3000 1000],[0 6001],[0 NaN],[0;6000]}
    verifyError(testCase,@()fit_physiology_alignment(w,6000,1,bad{1}), ...
        'fit_physiology_alignment:InvalidRange')
end
verifyError(testCase,@()fit_physiology_alignment(w,6000,1,[0 5900]), ...
    'fit_physiology_alignment:WindowOutsideRange')
end

function testRejectsIncompleteOrDisjointObservations(testCase)
eye = observations("EOG_bipolar",0.20,0.01);
ecg = observations("ECG",0.22,0.01);
for w = {eye([],:),eye(1:12,:),eye(1:80,:), ...
        [eye(1:50,:);ecg(51:end,:)],eye([1:40,61:100],:)}
    verifyError(testCase,@()fit_physiology_alignment(w{1},6000,1), ...
        'fit_physiology_alignment:InsufficientCoverage')
end
end

function testOpposingOffsetsAndDrifts(testCase)
eye = observations("EOG_M2",0.36,0.021);
for other = {observations("ECG",0.39,0.021), observations("ECG",0.37,0.007)}
    verifyError(testCase,@()fit_physiology_alignment([eye;other{1}],6000,2), ...
        'fit_physiology_alignment:ConflictingEstimates')
end
end

function testUnstableDriftAndWeakPrediction(testCase)
eye = observations("EOG_M2",0.50,0.03);
eye.delay_sec(51:end) = eye.delay_sec(51:end)+0.2;
verifyError(testCase,@()fit_physiology_alignment(eye,6000,1), ...
    'fit_physiology_alignment:UnstableTiming')
ecg = observations("ECG",0.25,0);
ecg.delay_sec = ecg.delay_sec + 0.025*(-1).^(1:100)';
verifyError(testCase,@()fit_physiology_alignment(ecg,6000,1), ...
    'fit_physiology_alignment:PoorPrediction')
end

function testSparseSecondaryDoesNotDetermineGlobalFit(testCase)
eye = observations("EOG_M2",0.56,0.04);
ecg = observations("ECG",0.30,0);
fit = fit_physiology_alignment([eye;ecg(1:3,:)],6000,[]);
verifyEqual(testCase,fit.support,"EOG_M2")
% Timing contradictions are checked on the original regional evidence.
eye.peak_r(40:70) = -eye.peak_r(40:70);
verifyError(testCase,@()fit_physiology_alignment(eye,6000,1), ...
    'fit_physiology_alignment:UnstablePolarity')
end

function testIsolatedOutlierInSparseAuxiliaryDoesNotBlockECG(testCase)
eye = observations("EOG_M2",0.56,0.04);
eye.delay_sec(1) = -1.42;
ecg = observations("ECG",0.56,0.04);
fit = fit_physiology_alignment([eye(1:6,:);ecg],6000,2);
verifyEqual(testCase,fit.reference,"ECG")
end

function testECGOnlyLimitAtEitherUsableEndpoint(testCase)
for direction = [-1 1]
    w = observations("ECG",direction,0);
    fit = fit_physiology_alignment(w,6000,[]);
    verifyEqual(testCase,fit.offset_sec,direction)
    for ecg = {observations("ECG",direction*1.001,0), ...
            observations("ECG",direction*1.02,-direction*0.04), ...
            observations("ECG",direction*0.98,direction*0.04)}
        verifyError(testCase,@()fit_physiology_alignment(ecg{1},6000,[]), ...
            'fit_physiology_alignment:ECGOnlyReviewRequired')
    end
end
end

function testECGOnlyLimitIgnoresExtrapolationOutsideUsableRange(testCase)
ecg = observations("ECG",0.98,0.018);
ecg.time_sec = ecg.time_sec+6000;
fit = fit_physiology_alignment(ecg,18000,[],[6000 12000]);
verifyGreaterThan(testCase,fit.offset_sec+fit.drift_sec_per_sec*18000,1)
ecg.delay_sec = flipud(ecg.delay_sec);
fit = fit_physiology_alignment(ecg,18000,[],[6000 12000]);
verifyGreaterThan(testCase,fit.offset_sec,1)
end

function testLargeECGShiftRequiresEligibleEOG(testCase)
ecg = observations("ECG",1.74,0.02);
eye = observations("EOG_M2",1.738,0.02);
% A few matching observations and a rejected full-length fit do not qualify.
other = observations("EOG_bipolar",1.738,0.02);
other.peak_r(1:50) = -other.peak_r(1:50);
verifyError(testCase,@()fit_physiology_alignment([ecg;eye(1:10,:);other],6000,[]), ...
    'fit_physiology_alignment:ECGOnlyReviewRequired')
fit = fit_physiology_alignment([ecg;eye],6000,[]);
verifyEqual(testCase,fit.reference,"EOG_M2")
eye.pair(:) = "EOG_bipolar";
fit = fit_physiology_alignment([ecg;eye],6000,[]);
verifyEqual(testCase,fit.reference,"ECG")
verifyEqual(testCase,fit.support,["EOG_bipolar","ECG"])
eye.delay_sec = eye.delay_sec-0.03;
verifyError(testCase,@()fit_physiology_alignment([ecg;eye],6000,[]), ...
    'fit_physiology_alignment:ConflictingEstimates')
end

function testNearSearchLimit(testCase)
for direction = [-1 1]
    eye = observations("EOG_M2",direction*2.45,0);
    fit = fit_physiology_alignment(eye,6000,[]);
    verifyEqual(testCase,fit.offset_sec,direction*2.45)
    eye = observations("EOG_M2",direction*2.44,direction*0.011);
    verifyError(testCase,@()fit_physiology_alignment(eye,6000,[]), ...
        'fit_physiology_alignment:SearchLimit')
end
end

function testFailedComparisonReportedAlongsideReliableReference(testCase)
w = observations("ECG",0.56,0);
w.delay_sec = w.delay_sec + 0.025*(-1).^(1:100)';
eog = observations("EOG_M2",0.56,0);
fit = fit_physiology_alignment([eog;w],6000,[]);
verifyEqual(testCase,fit.reference,"EOG_M2")
verifyTrue(testCase,contains(fit.pair_status(3),"held-out error"))
verifyTrue(testCase,all(isnan(fit.pair_models_sec(3,:))))
end

function testSmallUncertainDriftIsNotTreatedAsZero(testCase)
% Overall slope is zero, but omitting the first time bin permits a
% positive change over 5 ms and another omission gives negative drift.
w = observations("ECG",0.56,0);
bin_ms = [6 -5 -5 -3 -6 2 -6 -1 0 -1]';
w.delay_sec = w.delay_sec + repelem(bin_ms,10)/1000;
verifyError(testCase,@()fit_physiology_alignment(w,6000,1), ...
    'fit_physiology_alignment:AmbiguousDrift')
end

function w = observations(name,offset,change)
time_sec = (30:60:5999)';
pair = repmat(name,100,1);
delay_sec = offset+change*time_sec/6000;
peak_r = 0.6*ones(100,1);
status = repmat("accepted",100,1);
w = table(time_sec,pair,delay_sec,peak_r,status);
end

function testInteriorZoneExtrema(testCase)
z = [1200 1500 .05;3900 4200 -.05];
w = observations("ECG",.98,0);
w.delay_sec = w.delay_sec + physiology_delay(struct('offset_sec',0,'drift_sec_per_sec',0,'zones',z),w.time_sec);
verifyError(testCase,@()fit_physiology_alignment(w,6000,[],[],z), ...
    'fit_physiology_alignment:InvalidRange')
verifyError(testCase,@()fit_physiology_alignment(w,6000,[],[0 6000],z), ...
    'fit_physiology_alignment:ECGOnlyReviewRequired')
b = w;
b.pair(:) = "EOG_M2";
fit = fit_physiology_alignment([w;b],6000,[],[0 6000],z);
verifyEqual(testCase,physiology_delay(fit,[0 1350 2300 6000]),[.98 1.005 1.03 .98],'AbsTol',1e-9)
b.delay_sec = b.delay_sec+1.45;
verifyError(testCase,@()fit_physiology_alignment(b,6000,[],[0 6000],z), ...
    'fit_physiology_alignment:SearchLimit')
end

function testCommonDriftAcrossTwoZones(testCase)
z = [1250 1550 .048;4000 4060 -.01];
clock = struct('start_sec',0,'duration_sec',6000,'usable_sec',[0 6000]);
model = struct('offset_sec',.38,'drift_sec_per_sec',8e-6,'zones',z);
w = observations("ECG",0,0);
w.segment = ones(height(w),1);
w.delay_sec = physiology_delay(model,w.time_sec);
probes = cell(1,2);
for j = 1:2
    p.candidate.segment = 1;
    p.status = "accepted";
    p.fit.zone = z(j,:);
    p.fit.baseline = [.38+sum(z(1:j-1,3)),8e-6];
    p.width_sec = .25;
    t = (z(j,1)-120:z(j,2)+120)';
    p.before = table(t,physiology_delay(model,t),repmat("accepted",size(t)), ...
        'VariableNames',{'time_sec','delay_sec','status'});
    probes{j} = p;
end
fit = fit_recording_drift(w,clock,probes);
verifyEqual(testCase,fit.zones,z,'AbsTol',1e-10)
verifyEqual(testCase,fit.drift_sec_per_sec,8e-6,'AbsTol',1e-12)
probes{2}.status = "review";
probes{2}.candidate.center_sec = 4030;
probes{2}.reason = "Gap";
verifyError(testCase,@()fit_recording_drift(w,clock,probes), ...
    'fit_physiology_alignment:UnresolvedChange')
end

function testOverlappingProbeFlanksCountEachIncrementOnce(testCase)
% The two disjoint transitions share much of their remeasurement data.
% Both local flanks include part of the neighboring timing contribution.
z = [2100 2160 .022;2480 2540 -.013];
clock = struct('start_sec',0,'duration_sec',6000,'usable_sec',[0 6000]);
model = struct('offset_sec',.35,'drift_sec_per_sec',7e-6,'zones',z);
w = observations("ECG",0,0);
w.segment = ones(height(w),1);
w.delay_sec = physiology_delay(model,w.time_sec);
t = (1500:3100)';
p.before = table(t,physiology_delay(model,t),repmat("accepted",size(t)), ...
    'VariableNames',{'time_sec','delay_sec','status'});
p.candidate.segment = 1;
p.status = "accepted";
p.width_sec = .25;
probes = cell(1,2);
for j = 1:2
    p.fit.zone = z(j,:);
    p.fit.baseline = [.35+sum(z(1:j-1,3)),7e-6];
    probes{j} = p;
end
fit = fit_recording_drift(w,clock,probes);
verifyEqual(testCase,fit.zones,z,'AbsTol',1e-9)
end

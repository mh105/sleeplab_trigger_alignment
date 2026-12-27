function tests = test_secondary_ecg
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testScalpClockAndDisjointPredictions(testCase)
[w,c,p] = fixture(["EOG_M2","EOG_bipolar","ECG"],19,13);
verifyError(testCase,@()fit_recording_drift(w,c,{},"continuous"), ...
    'fit_physiology_alignment:ConflictingEstimates')
f = fit_recording_drift(w,c,{},"continuous",[],p);
verifyEqual(testCase,f.reference,"EOG_M2")
verifyEqual(testCase,f.support,["EOG_M2","EOG_bipolar"])
verifyFalse(testCase,f.review_required)
verifyEqual(testCase,f.corroboration.role(f.corroboration.pair=="ECG"),"partial support")
verifyEqual(testCase,f.partial_support,"ECG")
verifyEqual(testCase,physiology_delay(f,w.time_sec),.4+3e-6*w.time_sec,'AbsTol',1e-10)
% The visit spanning 1200 s crosses the first tenth. Other visits to
% this same position also occur in the first tenth. Exclude both sets.
z = f.secondary_ecg.windows;
i = find(z.time_sec==1170);
same = z.code==z.code(i);
train = same & z.bin~=z.bin(i) & z.episode~=z.episode(i);
verifyEqual(testCase,z.train_count(i),nnz(train))
verifyLessThan(testCase,nnz(train),nnz(same & z.bin~=z.bin(i)))
verifyLessThan(testCase,nnz(train),nnz(same & z.episode~=z.episode(i)))
verifyEqual(testCase,z.expected_sec,.013+.006*(z.code==3),'AbsTol',1e-10)
end

function testDeliveryCannotLoseOrRelearnBias(testCase)
[w,c,p] = fixture(["EOG_M2","EOG_bipolar","ECG"],19,13);
f = fit_recording_drift(w,c,{},"continuous",[],p);
a = w;
a.delay_sec = a.delay_sec-physiology_delay(f,a.time_sec);
[~,confirmed,issue] = verify_physiology_alignment(w,a,f,c.duration_sec,[]);
verifyEmpty(testCase,issue)
verifyEqual(testCase,confirmed.delay_sec,a.delay_sec)
idx = a.pair=="ECG" & p.codes==3;
missing = a;
missing.status(idx) = "weak";
a.delay_sec(idx) = 0;
for bad = {missing,a}
    [~,~,issue] = verify_physiology_alignment(w,bad{1},f,c.duration_sec,[]);
    verifyNotEmpty(testCase,issue)
end
end

function testInsufficientOrConflictingEvidence(testCase)
[w,c,p] = fixture(["EOG_M2","EOG_bipolar","ECG"],19,13);
missing = p;
missing.codes(w.time_sec>8000) = NaN;
large = w;
large.delay_sec(w.pair=="ECG") = large.delay_sec(w.pair=="ECG")+.040;
other = w;
other.delay_sec(w.pair=="EOG_bipolar") = other.delay_sec(w.pair=="EOG_bipolar")+.020;
check = @(x,y) fit_recording_drift(x,c,{},"continuous",[],y);
id = 'fit_physiology_alignment:ConflictingEstimates';
verifyError(testCase,@()check(w,missing),id)
verifyError(testCase,@()check(large,p),id)
verifyError(testCase,@()check(other,p),id)
% A new discrepancy halfway through a single position is not constant.
[bad,~,single] = fixture(["Mastoid","ECG"],16,16);
single.codes(:) = 3;
single.episodes(:) = 1;
idx = bad.pair=="ECG" & bad.time_sec>6000;
bad.delay_sec(idx) = bad.delay_sec(idx)+.008;
verifyError(testCase,@()check(bad,single),id)
verifyError(testCase,@()fit_recording_drift(w,c,{},"leading",[],p),id)
end

function testConstantBiasHoldsOutTimeAndFreezesDelivery(testCase)
[w,c,p] = fixture(["Mastoid","ECG"],16,16);
p.codes(:) = 0;
p.episodes(:) = 1;
% In one continuous position, a held tenth may never train its own bias.
test = w.pair=="ECG" & w.time_sec<1200;
w.delay_sec(test) = w.delay_sec(test)+.003;
p.collect = @(~) error('Unexpected waveform read');
f = fit_recording_drift(w,c,{},"continuous",[],p);
verifyEqual(testCase,f.secondary_ecg.method,"paired block constant")
verifyEqual(testCase,f.reference,"Mastoid")
verifyEqual(testCase,physiology_delay(f,w.time_sec),.4+3e-6*w.time_sec,'AbsTol',1e-10)
z = f.secondary_ecg.windows;
verifyEqual(testCase,z.expected_sec,.016*ones(height(z),1),'AbsTol',1e-10)
verifyEqual(testCase,z.error_sec,.003*(z.bin==1),'AbsTol',1e-10)
verifyEqual(testCase,z.train_count(1),sum(f.secondary_ecg.blocks.windows(2:end)))
verifyEmpty(testCase,validate_secondary_ecg(w,f,p,false))
after = w;
after.delay_sec = after.delay_sec-physiology_delay(f,w.time_sec);
[~,~,issue] = verify_physiology_alignment(w,after,f,c.duration_sec,[]);
verifyEmpty(testCase,issue)
after.delay_sec(after.pair=="ECG") = 0;
[~,~,issue] = verify_physiology_alignment(w,after,f,c.duration_sec,[]);
verifyNotEmpty(testCase,issue)
end

function testConstantBiasCannotBorrowAcrossSegments(testCase)
[w,c,p] = fixture(["EOG_M2","ECG"],17,17);
late = w.time_sec>=6000;
w.segment(late) = 2;
c.start_sec(2,1) = 6000;
w.local_sec(late) = w.time_sec(late)-6000;
w.delay_sec(late & w.pair=="ECG") = w.delay_sec(late & w.pair=="ECG")-.003;
f = fit_recording_drift(w,c,{},"continuous",[],p);
z = f.secondary_ecg.windows;
verifyEqual(testCase,z.expected_sec,.017-.003*(z.segment==2),'AbsTol',1e-10)
% Even when 90% of the night has a validated comparison, a separate
% short segment cannot inherit its neighbor's constant.
late = w.time_sec>=10800;
c.start_sec(2) = 10800;
w.segment = 1+late;
w.local_sec = w.time_sec-10800*late;
verifyError(testCase,@()fit_recording_drift(w,c,{},"continuous",[],p), ...
    'fit_physiology_alignment:ConflictingEstimates')
end

function testSparseSegmentCannotHideLaterConflictOrViceVersa(testCase)
[w,c,p] = fixture(["Mastoid","ECG"],17,17);
c.start_sec = [0;6000];
w.segment = 1+(w.time_sec>=6000);
w.local_sec = w.time_sec-6000*(w.segment-1);
p.episodes = w.segment;
p.codes(:) = 3;
p.collect = @(~) error('A measured conflict must prevent pooling.');
for sparse = [1 2]
    bad = w;
    drop = w.segment==sparse & w.pair=="Mastoid" & mod(w.time_sec,1200)>240;
    bad.status(drop) = "weak";
    conflict = w.segment~=sparse & w.pair=="ECG" & w.local_sec>=2400 & w.local_sec<3600;
    bad.delay_sec(conflict) = bad.delay_sec(conflict)+.007;
    verifyError(testCase,@()fit_recording_drift(bad,c,{},"continuous",[],p), ...
        'fit_physiology_alignment:ConflictingEstimates')
end
end

function testAdjustedECGCanPartiallySupportScalpTiming(testCase)
for reference = ["Mastoid","EOG_M2"]
    [w,c,p] = fixture([reference,"ECG"],19,13);
    f = fit_recording_drift(w,c,{},"continuous",[],p);
    verifyFalse(testCase,f.review_required)
    verifyEqual(testCase,f.support,reference)
    verifyEqual(testCase,f.partial_support,"ECG")
    row = f.corroboration(f.corroboration.pair=="ECG",:);
    verifyTrue(testCase,row.position_corrected)
    verifyEqual(testCase,row.raw_drift_difference_ms,0,'AbsTol',1e-9)
    verifyEqual(testCase,row.drift_difference_ms,0,'AbsTol',1e-9)
    verifyEqual(testCase,physiology_delay(f,w.time_sec),.4+3e-6*w.time_sec,'AbsTol',1e-10)
    verifyFalse(testCase,ismember("ECG",pooled_physiology_pairs(f)))
    a = w;
    a.delay_sec = a.delay_sec-physiology_delay(f,a.time_sec);
    [delivery,~,issue] = verify_physiology_alignment(w,a,f,c.duration_sec,[]);
    verifyEmpty(testCase,issue)
    verifyEqual(testCase,delivery.corroboration.role(f.corroboration.pair=="ECG"),"partial support")
end
end

function testSegmentBiasCanTiltRawDriftWithoutLosingSupport(testCase)
% Two trigger segments share one scalp clock. A smaller bias in the
% second segment tilts the raw ECG fit by more than 10 ms.
[w,c,p] = fixture(["Mastoid","ECG"],18,18);
c.start_sec = [0;6000];
w.segment = 1+(w.time_sec>=6000);
w.local_sec = w.time_sec-6000*(w.segment-1);
p.codes(:) = 3;
p.episodes = w.segment;
late = w.pair=="ECG" & w.segment==2;
w.delay_sec(late) = w.delay_sec(late)-.009;
f = fit_recording_drift(w,c,{},"continuous",[],p);
verifyFalse(testCase,f.review_required)
verifyEqual(testCase,f.reference,"Mastoid")
verifyEqual(testCase,f.partial_support,"ECG")
verifyEqual(testCase,physiology_delay(f,w.time_sec),.4+3e-6*w.time_sec,'AbsTol',1e-10)
after = w;
after.delay_sec = after.delay_sec-physiology_delay(f,w.time_sec);
[delivery,~,issue] = verify_physiology_alignment(w,after,f,c.duration_sec,[]);
verifyEmpty(testCase,issue)
for report = {f.corroboration,delivery.corroboration}
    r = report{1};
    i = r.pair=="ECG";
    verifyEqual(testCase,r.role(i),"partial support")
    verifyLessThan(testCase,r.raw_drift_difference_ms(i),-10)
    verifyEqual(testCase,r.drift_difference_ms(i),0,'AbsTol',1e-9)
end
end

function testPartialSupportChecksRawDistanceAndRefittedDrift(testCase)
[w,c,p] = fixture(["EOG_M2","ECG"],19,13);
f = fit_recording_drift(w,c,{},"continuous",[],p);
i = f.corroboration.pair=="ECG";
far = f;
far.secondary_ecg.original.max_difference_ms(i) = 26;
r = corroborate_physiology(w,far);
verifyEqual(testCase,r.role(i),"position bias")
% Keep the raw slope in agreement and challenge only the refit.
f.secondary_ecg.model_sec(2) = f.secondary_ecg.model_sec(2)+.010003;
[r,issue] = corroborate_physiology(w,f);
verifyEqual(testCase,issue.identifier,'fit_physiology_alignment:ConflictingEstimates')
verifyEqual(testCase,r.role(i),"conflict")
verifyEqual(testCase,r.raw_drift_difference_ms(i),0,'AbsTol',1e-9)
verifyEqual(testCase,r.drift_difference_ms(i),10.003,'AbsTol',1e-9)
end

function testSparseECGWithoutIndependentDriftStaysOnHold(testCase)
[w,c,p] = fixture(["Mastoid","ECG"],21,16);
w.status(w.pair=="ECG" & w.time_sec>9600) = "weak";
f = fit_recording_drift(w,c,{},"continuous",[],p);
verifyEmpty(testCase,f.secondary_ecg.model_sec)
verifyTrue(testCase,f.review_required)
verifyEmpty(testCase,f.partial_support)
verifyEqual(testCase,f.corroboration.role(f.corroboration.pair=="ECG"),"position bias")
end

function testPartialECGRejectsUnexplainedRunsAndLostEndpoints(testCase)
[w,c,p] = fixture(["Mastoid","ECG"],19,13);
f = fit_recording_drift(w,c,{},"continuous",[],p);
idx = find(w.pair=="ECG");
% Three consecutive samples fit under the p95 budget of either position.
bad = w;
bad.delay_sec(idx(43:45)) = bad.delay_sec(idx(43:45))+.055;
held = fit_recording_drift(bad,c,{},"continuous",[],p);
verifyTrue(testCase,held.review_required)
verifyEmpty(testCase,held.partial_support)
after = w;
after.delay_sec = after.delay_sec-physiology_delay(f,w.time_sec);
bad = after;
bad.delay_sec(idx(43:45)) = bad.delay_sec(idx(43:45))-.055;
[~,~,issue] = verify_physiology_alignment(w,bad,f,c.duration_sec,[]);
verifyEqual(testCase,issue.identifier,'verify_physiology_alignment:LostCorroboration')
% An edge guard changes the coverage denominator but cannot remove the
% requirement for independent evidence reaching both ends.
after.status(idx(1:42)) = "edge";
[~,~,issue] = verify_physiology_alignment(w,after,f,c.duration_sec,[]);
verifyEqual(testCase,issue.identifier,'verify_physiology_alignment:LostCorroboration')
end

function testIndependentRestartAndSegmentChecks(testCase)
[w,c,p] = fixture(["EOG_M2","EOG_bipolar","ECG"],19,13);
c.start_sec = [0;6030];
c.restarts = table(1,2,5970,6030,5970,6030,'VariableNames', ...
    {'before_segment','after_segment','gap_start_sec','gap_end_sec','flat_start_sec','flat_end_sec'});
late = w.time_sec>=6030;
w.segment(late) = 2;
w.local_sec(late) = w.time_sec(late)-6030;
w.delay_sec(late) = w.delay_sec(late)+.16;
f = fit_recording_drift(w,c,{},"continuous",[],p);
verifyEqual(testCase,f.restarts.shift_sec,.16,'AbsTol',1e-10)
verifyEqual(testCase,f.secondary_ecg.shifts_sec,.16,'AbsTol',1e-10)
verifyEqual(testCase,unique(f.secondary_ecg.windows.era),[1;2])
% A new ECG discrepancy across the restart stays visible on the raw fit.
w.delay_sec(late & w.pair=="ECG") = w.delay_sec(late & w.pair=="ECG")-.019;
verifyError(testCase,@()fit_recording_drift(w,c,{},"continuous",[],p), ...
    'fit_physiology_alignment:ConflictingEstimates')
end

function testConstantBiasRespectsRestartAndLocalHoldouts(testCase)
[w,c,p] = fixture(["Mastoid","ECG"],17,17);
c.start_sec = [0;6030];
c.restarts = table(1,2,5970,6030,5970,6030,'VariableNames', ...
    {'before_segment','after_segment','gap_start_sec','gap_end_sec','flat_start_sec','flat_end_sec'});
late = w.time_sec>=6030;
w.segment(late) = 2;
w.local_sec(late) = w.time_sec(late)-6030;
p.codes(:) = 3;
p.episodes = w.segment;
for step = [0 .160]
    current = w;
    current.delay_sec(late) = current.delay_sec(late)+step;
    f = fit_recording_drift(current,c,{},"continuous",[],p);
    verifyEqual(testCase,f.reference,"Mastoid")
    verifyEqual(testCase,f.restarts.shift_sec,step,'AbsTol',1e-10)
    verifyEqual(testCase,f.secondary_ecg.shifts_sec,step,'AbsTol',1e-10)
    summary = ecg_bias_summary(f);
    verifyTrue(testCase,summary.validation)
    verifyEqual(testCase,summary.raw_max_difference_ms,17,'AbsTol',1e-8)
    verifyEqual(testCase,summary.scored_max_difference_ms,0,'AbsTol',1e-8)
    z = f.secondary_ecg.windows;
    verifyEqual(testCase,unique(z.era),[1;2])
    verifyEqual(testCase,z.expected_sec,.017*ones(height(z),1),'AbsTol',1e-10)
end
end

function testPassingAndECGOnlyCasesUnchanged(testCase)
[w,c,p] = fixture(["EOG_M2","ECG"],7,1);
for mode = ["continuous","leading"]
    raw = fit_recording_drift(w,c,{},mode);
    f = fit_recording_drift(w,c,{},mode,[],p);
    verifyFalse(testCase,isfield(f,'secondary_ecg'))
    verifyEqual(testCase,f.support,["EOG_M2","ECG"])
    verifyEqual(testCase,rmfield(f,'ecg_diagnostic'),raw)
    stats = ecg_bias_summary(f);
    verifyFalse(testCase,stats.validation)
    verifyEqual(testCase,stats.method,"position")
    verifyEqual(testCase,stats.predicted,200)
    verifyEqual(testCase,stats.raw_p95_ms,7,'AbsTol',1e-8)
    verifyEqual(testCase,stats.scored_p95_ms,0,'AbsTol',1e-8)
    verifyEqual(testCase,stats.raw_max_difference_ms, ...
        raw.corroboration.max_difference_ms(raw.corroboration.pair=="ECG"),'AbsTol',1e-8)
    verifyEqual(testCase,stats.scored_max_difference_ms,0,'AbsTol',1e-8)
end
[w,c,p] = fixture("ECG",19,13);
f = fit_recording_drift(w,c,{},"continuous",[],p);
verifyFalse(testCase,isfield(f,'secondary_ecg'))
verifyFalse(testCase,isfield(f,'ecg_diagnostic'))
verifyTrue(testCase,f.review_required)
verifyEqual(testCase,f.review_id,"fit_physiology_alignment:ECGOnlyReviewRequired")
end

function testDiagnosticPreservesUnknownAndFreezesDelivery(testCase)
[w,c,p] = fixture(["Mastoid","ECG"],7,1);
unknown = w.time_sec<1200;
p.codes(unknown) = NaN;
p.episodes(unknown) = NaN;
f = fit_recording_drift(w,c,{},"continuous",[],p);
q = f.ecg_diagnostic;
verifyEqual(testCase,nnz(isfinite(q.windows.expected_sec)),180)
verifyEqual(testCase,q.windows.error_sec(1:20),q.windows.residual_sec(1:20))
a = w;
a.delay_sec = a.delay_sec-physiology_delay(f,a.time_sec);
a.delay_sec(a.pair=="ECG") = a.delay_sec(a.pair=="ECG")+.002;
a.status(a.time_sec==30) = "edge";
a.status(a.time_sec==1230 & a.pair=="ECG") = "weak";
[d,~,issue] = verify_physiology_alignment(w,a,f,c.duration_sec,[]);
verifyEmpty(testCase,issue)
verifyFalse(testCase,isfield(d,'secondary_ecg'))
z = d.ecg_diagnostic;
verifyEqual(testCase,z.expected_sec,q.windows.expected_sec)
verifyEqual(testCase,z.delivered_error_sec,z.error_sec+.002,'AbsTol',1e-10)
summary = ecg_bias_summary(f,z);
verifyEqual(testCase,[summary.windows summary.predicted summary.shared],[198 179 198])
verifyEqual(testCase,summary.scored_paired_median_abs_ms,2,'AbsTol',1e-9)
verifyTrue(testCase,isnan(summary.scored_drift_difference_ms))
end

function testDiagnosticCannotAddOrRemoveDeliveryFailure(testCase)
[w,c,p] = fixture(["Mastoid","ECG"],7,1);
f = fit_recording_drift(w,c,{},"continuous",[],p);
raw = rmfield(f,'ecg_diagnostic');
a = w;
a.delay_sec = a.delay_sec-physiology_delay(f,a.time_sec);
% Eight changed windows fail one position's p95 but pass the original
% whole-recording ECG check. A larger loss must still block delivery.
idx = find(w.pair=="ECG" & p.codes==3);
a.delay_sec(idx(1:8)) = -.012;
for missing = [false true]
    if missing, a.status(a.pair=="ECG") = "weak"; end
    [d0,~,issue0] = verify_physiology_alignment(w,a,raw,c.duration_sec,[]);
    [d,~,issue] = verify_physiology_alignment(w,a,f,c.duration_sec,[]);
    verifyEqual(testCase,rmfield(d,'ecg_diagnostic'),d0)
    if missing
        verifyEqual(testCase,issue.identifier,'verify_physiology_alignment:LostCorroboration')
        verifyEqual(testCase,issue.identifier,issue0.identifier)
        summary = ecg_bias_summary(f,d.ecg_diagnostic);
        verifyEqual(testCase,summary.windows,0)
        verifyTrue(testCase,isnan(summary.scored_p95_ms))
    else
        verifyEmpty(testCase,issue)
        verifyEmpty(testCase,issue0)
    end
end
end

function testDiagnosticConstantAndNoPrediction(testCase)
[w,c,p] = fixture(["Mastoid","ECG"],6,6);
p.codes(:) = 3;
p.episodes(:) = 1;
f = fit_recording_drift(w,c,{},"continuous",[],p);
verifyEqual(testCase,f.ecg_diagnostic.method,"paired block constant")
verifyFalse(testCase,isfield(f,'secondary_ecg'))
p.codes(:) = NaN;
f = fit_recording_drift(w,c,{},"continuous",[],p);
verifyFalse(testCase,isfield(f,'ecg_diagnostic'))
verifyEqual(testCase,f.reference,"Mastoid")
verifyEqual(testCase,f.support,["ECG","Mastoid"])
end

function testLocalPeakOnly(testCase)
[w,c,p] = fixture(["EOG_M2","ECG"],17,7);
candidate = table(1,"ECG",3000,-.010, ...
    'VariableNames',{'segment','pair','center_sec','contrast_sec'});
probe = {struct('candidate',candidate,'status',"review",'allow_retention',true,'reason',"step")};
probe{1}.regular_width_sec = 60;
for width = [10 20]
    time_sec = (2520+width/2:width:3480)';
    b = table(time_sec,repmat("EOG_M2",size(time_sec)),.4+3e-6*time_sec, ...
        .7*ones(size(time_sec)),repmat("accepted",size(time_sec)), ...
        'VariableNames',{'time_sec','pair','delay_sec','peak_r','status'});
    probe{1}.("windows"+width) = b;
    b.delay_sec(:) = 0;
    probe{1}.("after"+width) = b;
end
id = 'fit_physiology_alignment:UnresolvedChange';
verifyError(testCase,@()fit_recording_drift(w,c,probe,"continuous"),id)
[f,out] = fit_recording_drift(w,c,probe,"continuous",[],p);
verifyEqual(testCase,f.corroboration.role(f.corroboration.pair=="ECG"),"agreeing fit")
q = out{1}.retention;
verifyTrue(testCase,q.position)
verifyEqual(testCase,q.raw_max_abs_sec,.017,'AbsTol',1e-10)
verifyLessThan(testCase,q.max_abs_sec,1e-10)
verifyEqual(testCase,q.flank_sec,-.010,'AbsTol',1e-10)
a = w;
a.delay_sec = a.delay_sec-physiology_delay(f,a.time_sec);
[~,issue] = verify_retained_drift(out,w,f,a);
verifyEmpty(testCase,issue)
for x = [2790 3090]
    bad = a;
    idx = bad.pair=="ECG" & bad.time_sec==x;
    if x==2790, bad.status(idx)="weak"; else, bad.delay_sec(idx)=.018; end
    [~,issue] = verify_retained_drift(out,w,f,bad);
    verifyNotEmpty(testCase,issue)
end
lost = out;
lost{1}.after10.delay_sec(10) = .020;
[~,issue] = verify_retained_drift(lost,w,f,a);
verifyNotEmpty(testCase,issue)
% A raw 18 ms flank difference must fail even with small corrected peaks.
a.delay_sec = a.delay_sec-.004*sign(a.time_sec-3000);
[~,issue] = verify_retained_drift(out,w,f,a);
verifyEqual(testCase,issue.identifier,id)
gap = w;
gap.status(w.pair=="ECG" & abs(w.time_sec-2820)<120) = "weak";
verifyError(testCase,@()fit_recording_drift(gap,c,probe,"continuous",[],p),id)
end

function [w,c,p] = fixture(names,high,low)
c = struct('start_sec',0,'duration_sec',12000,'usable_sec',[0 12000]);
time_sec = repelem((30:60:12000)',numel(names));
pair = repmat(names(:),200,1);
segment = ones(size(time_sec));
status = repmat("accepted",size(time_sec));
peak_r = .7*segment;
episodes = ceil(time_sec/600);
if numel(names)==3, episodes = ceil((time_sec+120)/300); end
codes = 3+3*mod(episodes-1,2);
p = struct('codes',codes,'episodes',episodes,'widths',60);
delay_sec = .4+3e-6*time_sec+(pair=="ECG").*(low+(high-low)*(codes==3))/1000;
w = table(time_sec,segment,pair,status,peak_r,delay_sec);
w.local_sec = time_sec;
end

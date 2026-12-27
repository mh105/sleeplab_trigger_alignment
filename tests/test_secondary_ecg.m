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
verifyEqual(testCase,f.corroboration.role(f.corroboration.pair=="ECG"),"position bias")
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
single = p;
single.codes(:) = 3;
single.episodes(:) = 1;
large = w;
large.delay_sec(w.pair=="ECG") = large.delay_sec(w.pair=="ECG")+.040;
other = w;
other.delay_sec(w.pair=="EOG_bipolar") = other.delay_sec(w.pair=="EOG_bipolar")+.020;
check = @(x,y) fit_recording_drift(x,c,{},"continuous",[],y);
id = 'fit_physiology_alignment:ConflictingEstimates';
verifyError(testCase,@()check(w,single),id)
verifyError(testCase,@()check(large,p),id)
verifyError(testCase,@()check(other,p),id)
% A constant lead shift or a change that happens only once cannot be
% attributed to repeated body positions.
for change = [0 .008]
    bad = w;
    idx = w.pair=="ECG";
    t = w.time_sec(idx);
    bad.delay_sec(idx) = .4+3e-6*t+.016+change*(t>6000);
    verifyError(testCase,@()check(bad,p),id)
end
verifyError(testCase,@()fit_recording_drift(w,c,{},"leading",[],p),id)
end

function testAdjustedECGCannotCorroborateItself(testCase)
[w,c,p] = fixture(["EOG_M2","ECG"],19,13);
f = fit_recording_drift(w,c,{},"continuous",[],p);
verifyTrue(testCase,f.review_required)
verifyEqual(testCase,f.support,"EOG_M2")
verifyFalse(testCase,ismember("ECG",pooled_physiology_pairs(f)))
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

function testPassingAndECGOnlyCasesUnchanged(testCase)
[w,c,p] = fixture(["EOG_M2","ECG"],7,1);
f = fit_recording_drift(w,c,{},"continuous",[],p);
verifyFalse(testCase,isfield(f,'secondary_ecg'))
verifyEqual(testCase,f.support,["EOG_M2","ECG"])
[w,c,p] = fixture("ECG",19,13);
f = fit_recording_drift(w,c,{},"continuous",[],p);
verifyFalse(testCase,isfield(f,'secondary_ecg'))
verifyTrue(testCase,f.review_required)
verifyEqual(testCase,f.review_id,"fit_physiology_alignment:ECGOnlyReviewRequired")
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

function tests = test_ecg_position_report
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testHoldOutWholeEpisodeAndTimeBin(testCase)
[w,fit,code,episode] = example();
% The first episode straddles a tenth. The following episode of the same
% position starts inside the second tenth. Neither may predict these rows.
code(1:25) = 6;
episode(1:25) = 1;
code(26:40) = 6;
w.delay_sec(1:40) = w.delay_sec(1:40)+.03;
q = ecg_position_report(w,fit,code,episode,60);
verifyEqual(testCase,q.windows.predicted_sec(21:25),.005*ones(5,1),'AbsTol',1e-12)
verifyEqual(testCase,q.windows.train_count(21:25),80*ones(5,1))
verifyFalse(testCase,q.active)
verifyTrue(testCase,all(isnan(q.windows.expected_sec)))
end

function testSameTimeReferenceAndSensitivity(testCase)
[w,fit,code,episode] = example();
mast = w;
mast.pair(:) = "Mastoid";
mast.delay_sec = physiology_delay(fit,w.time_sec)-.011;
mast.status(10) = "weak";
q = ecg_position_report([w;mast],fit,[code;code],[episode;episode],60);
verifyEqual(testCase,q.drift_difference_sec,0,'AbsTol',1e-10)
verifyEqual(testCase,q.summary.median_ecg_minus_mastoid_sec,[.006;.016],'AbsTol',1e-10)
verifyTrue(testCase,isnan(q.windows.minus_Mastoid_sec(10)))
w.delay_sec = w.delay_sec+.012*w.time_sec/12000;
fit.ecg_position = ecg_position_report(w,fit,code,episode,60);
verifyEqual(testCase,fit.ecg_position.drift_difference_sec,.012,'AbsTol',1e-10)
[~,issue] = check_ecg_position_drift(fit);
verifyEqual(testCase,issue.identifier,'align_recordings:ECGPositionDriftReview')
fit.pool.support = "Mastoid";
t = (600:1200:12000)';
fit.pool.blocks = table(repmat("Mastoid",10,1),true(10,1),t-100,t+100,-10*ones(10,1), ...
    'VariableNames',{'pair','selected','start_sec','end_sec','delay_ms'});
[report,issue] = check_ecg_position_drift(fit);
verifyEmpty(testCase,issue)
verifyTrue(testCase,report.supports_original)
% A better alternative prompts investigation, never an automatic switch.
fit.pool.blocks.delay_ms = -10+.012*t/12;
[report,issue] = check_ecg_position_drift(fit);
verifyNotEmpty(testCase,issue)
verifyFalse(testCase,report.supports_original)
fit.reference = "Mastoid";
[~,issue] = check_ecg_position_drift(fit);
verifyEmpty(testCase,issue)
end

function testNoPositionOrNoIndependentRepeats(testCase)
[w,fit,code,episode] = example();
q = ecg_position_report(w,fit,nan(size(code)),nan(size(episode)),60);
verifyEmpty(testCase,q.summary)
verifyTrue(testCase,isnan(q.drift_difference_sec))
% One position per half cannot identify a body-position effect.
steps = 1+(w.time_sec>=6000);
q = ecg_position_report(w,fit,steps,steps,60);
verifyTrue(testCase,all(isnan(q.windows.predicted_sec)))
% Training may not cross either a trigger or a clinical break.
w = w(1:40,:);
w.segment(21:40) = 2;
q = ecg_position_report(w,fit,code(1:40),episode(1:40),[60;60]);
verifyTrue(testCase,all(isnan(q.windows.predicted_sec)))
w.segment(:) = 1;
fit.restarts = table(1200,.2,'VariableNames',{'gap_end_sec','shift_sec'});
q = ecg_position_report(w,fit,code(1:40),episode(1:40),60);
verifyTrue(testCase,all(isnan(q.windows.predicted_sec)))
end

function [w,fit,code,episode] = example()
t = (30:60:12000)';
fit = struct('reference',"ECG",'offset_sec',.5,'drift_sec_per_sec',3e-6,'usable_sec',[0 12000]);
episode = ceil(t/600);
code = 6*mod(episode+1,2);
w = table(t,ones(size(t)),repmat("ECG",200,1),repmat("accepted",200,1), ...
    physiology_delay(fit,t)+.005*sign(code-3), ...
    'VariableNames',{'time_sec','segment','pair','status','delay_sec'});
end

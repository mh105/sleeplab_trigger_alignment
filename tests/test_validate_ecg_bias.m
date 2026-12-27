function tests = test_validate_ecg_bias
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testConstantAdjustmentOnlyAndFrozenDelivery(testCase)
for sign = [-1 1]
    [fit,w] = example(sign);
    verifyEqual(testCase,fit.ecg_holdout.error_sec,w.delay_sec-physiology_delay(fit,w.time_sec),'AbsTol',1e-10)
    result = calibrate_ecg_offset(fit,w);
    verifyTrue(testCase,result.ecg_position.active)
    verifyEqual(testCase,result.ecg_calibration.adjustment_ms,sign*11)
    verifyEqual(testCase,result.ecg_position.raw_p95_sec,.016,'AbsTol',1e-10)
    verifyLessThan(testCase,result.ecg_position.scored_p95_sec,1e-10)
    t = w.time_sec;
    verifyEqual(testCase,physiology_delay(result,t)-physiology_delay(fit,t), ...
        repmat(sign*.011,size(t)),'AbsTol',1e-10)
    after = w;
    after.delay_sec = w.delay_sec-physiology_delay(result,t);
    [delivery,confirmed,issue] = verify_physiology_alignment(w,after,result,12000,[]);
    verifyEmpty(testCase,issue)
    verifyEqual(testCase,confirmed.delay_sec,after.delay_sec)
    verifyEqual(testCase,delivery.p95_abs_sec,.016,'AbsTol',1e-10)
    verifyLessThan(testCase,delivery.validation_p95_sec,1e-10)
    % Delivery can never learn the error it needs to remove.
    after.delay_sec = after.delay_sec+.016;
    [~,~,issue] = verify_physiology_alignment(w,after,result,12000,[]);
    verifyEqual(testCase,issue.identifier,'verify_physiology_alignment:ResidualDelay')
    bad = w;
    bad.time_sec(1) = 3;
    verifyError(testCase,@()expected_ecg_bias(result,bad),'expected_ecg_bias:GridMismatch')
end
end

function testScalpAndECGTrainingAreDisjoint(testCase)
[fit,w] = example(-1);
b = fit.pool.blocks;
% Withholding a whole bin also drops its scalp block. Changing the test
% waveform and the proposed adjustment must not train its expectation.
q = validate_ecg_bias(fit,b,-.011);
b.delay_ms(1) = 1000;
w.delay_sec(1:20) = 2;
z = fit.ecg_position.windows;
fit.ecg_position = ecg_position_report(w,fit,z.code,z.episode,60);
q2 = validate_ecg_bias(fit,b,-.012);
verifyEqual(testCase,q2.windows.expected_sec(1:20),q.windows.expected_sec(1:20),'AbsTol',1e-12)
verifyTrue(testCase,all(isfinite(q2.windows.expected_sec(1:20))))
end

function testConstantCalibrationUsesHeldOutProbePrediction(testCase)
[fit,w] = example(-1);
fit.boundary_errors_sec = [-.005;-.005];
fit.ecg_probes = struct('probe',1,'segment',1,'era',1,'code',6, ...
    'interval_sec',[600 1200],'bias_sec',0,'knots',1:2);
result = calibrate_ecg_offset(fit,w);
verifyEqual(testCase,result.ecg_calibration.adjustment_ms,-11)
verifyEqual(testCase,ecg_drift_bias(result,1),.016,'AbsTol',1e-10)
verifyEqual(testCase,result.boundary_errors_sec,[0;0],'AbsTol',1e-10)
% No eligible prediction for the indicated interval.
fit.ecg_probes.interval_sec = [0 600];
result = calibrate_ecg_offset(fit,w);
verifyEqual(testCase,result.ecg_calibration.adjustment_ms,0)
end

function testLocalMedianAloneNeedsPrediction(testCase)
[fit,w] = example(-1);
fit.pool.blocks{:,6:10} = -9*ones(height(fit.pool.blocks),5);
fit.boundary_errors_sec = [-.005;-.005];
fit.ecg_probes = struct('probe',1,'segment',1,'era',1,'code',6, ...
    'interval_sec',[600 1200],'bias_sec',0,'knots',1:2,'raw_median_sec',.005);
result = calibrate_ecg_offset(fit,w);
verifyTrue(testCase,result.ecg_position.active)
verifyEqual(testCase,result.ecg_calibration.adjustment_ms,-9)
verifyEqual(testCase,ecg_drift_bias(result,1),.014,'AbsTol',1e-10)
verifyEqual(testCase,result.boundary_errors_sec,[0;0],'AbsTol',1e-10)
fit.ecg_probes.interval_sec = [0 600];
result = calibrate_ecg_offset(fit,w);
verifyEqual(testCase,result.ecg_calibration.adjustment_ms,0)
end

function testWeakOrIrreproducibleEvidenceCannotRescueCalibration(testCase)
[fit,w] = example(-1);
for k = 1:10
    changed = fit;
    switch k
        case 1, changed = rmfield(fit,'ecg_position');
        case 2, changed.trigger_mode = "leading";
        case 3, changed.ecg_position.drift_difference_sec = .011;
        case 4, changed.ecg_position.windows.predicted_sec(:) = 0;
        case 5, changed.ecg_position.windows.predicted_sec(1:60) = NaN;
        case 6, changed.ecg_holdout.time_sec(1) = 900;
        case 7, changed.held_out_p95_sec(fit.pair_names=="ECG") = .020;
        case 8, changed.local_holdout_p95_sec = repmat(.006,4,6);
        case 9, changed.ecg_position.windows.episode(:) = 1;
        case 10, changed.ecg_position.windows.predicted_sec(:) = -.04;
    end
    result = calibrate_ecg_offset(changed,w);
    verifyEqual(testCase,result.ecg_calibration.adjustment_ms,0,sprintf('Guard %d',k))
    verifyEqual(testCase,result.offset_sec,fit.offset_sec,sprintf('Guard %d',k))
end
end

function testFailedPredictionDoesNotDropTheDisputedState(testCase)
[fit,w] = example(-1);
b = fit.pool.blocks;
q = validate_ecg_bias(fit,b,-.011);
% Changing outcomes can veto the validation, never clear the prediction
% for a poorly predicted state in order to improve the aggregate score.
idx = q.windows.code==6;
fit.ecg_position.windows.residual_sec(idx) = -.005;
bad = validate_ecg_bias(fit,b,-.011);
verifyFalse(testCase,bad.active)
verifyEqual(testCase,bad.windows.expected_sec,q.windows.expected_sec)
end

function testRarePositionCannotDisappearAtDelivery(testCase)
[fit,w] = example(-1);
z = fit.ecg_position.windows;
rare = [11:15 51:55];
z.code(rare) = 4;
fit.ecg_position = ecg_position_report(w,fit,z.code,z.episode,60);
result = calibrate_ecg_offset(fit,w);
verifyTrue(testCase,result.ecg_position.active)
after = w;
after.delay_sec = w.delay_sec-physiology_delay(result,w.time_sec);
after.delay_sec(rare) = after.delay_sec(rare)+.020;
[d,~,issue] = verify_physiology_alignment(w,after,result,12000,[]);
verifyLessThan(testCase,d.validation_p95_sec,.015)
verifyEqual(testCase,issue.identifier,'verify_physiology_alignment:ECGPosition')
after.status(rare) = "weak";
[~,~,issue] = verify_physiology_alignment(w,after,result,12000,[]);
verifyEqual(testCase,issue.identifier,'verify_physiology_alignment:ECGPosition')
end

function testUnknownWindowsRemainInBothScores(testCase)
[fit,w] = example(-1);
fit.ecg_position.windows.predicted_sec(1) = NaN;
result = calibrate_ecg_offset(fit,w);
verifyTrue(testCase,result.ecg_position.active)
bias = expected_ecg_bias(result,w);
verifyEqual(testCase,bias(1),0)
verifyEqual(testCase,result.ecg_position.windows.scored_holdout_sec(1),.006,'AbsTol',1e-10)
% Unknown observations that exceed the limit still count against p95.
fit.ecg_position.windows.predicted_sec(11:20:191) = NaN;
fit.ecg_position.windows.predicted_sec(12) = NaN;
result = calibrate_ecg_offset(fit,w);
verifyEqual(testCase,result.ecg_calibration.adjustment_ms,0)
end

function testRetainedContrastUsesRawFlanks(testCase)
[fit,w] = example(-1);
fit = calibrate_ecg_offset(fit,w);
candidate = table(1,"ECG",3000,.010, ...
    'VariableNames',{'segment','pair','center_sec','contrast_sec'});
p = {struct('candidate',candidate,'status',"review",'allow_retention',true,'reason',"step")};
[p,issue] = verify_retained_drift(p,w,fit);
verifyEmpty(testCase,issue)
verifyEqual(testCase,p{1}.retention.raw_max_abs_sec,.016,'AbsTol',1e-10)
verifyLessThan(testCase,p{1}.retention.max_abs_sec,1e-10)
after = w;
after.delay_sec = w.delay_sec-physiology_delay(fit,w.time_sec)+.004*sign(w.time_sec-3000);
[~,issue] = verify_retained_drift(p,w,fit,after);
verifyEqual(testCase,issue.identifier,'fit_physiology_alignment:UnresolvedChange')
end

function [fit,w] = example(direction)
n = 200;
t = (30:60:12000)';
episode = ceil(t/600);
code = 6*mod(episode+1,2);
d = .5+3e-6*t+.005*sign(code-3);
w = table(t,t,ones(n,1),repmat("ECG",n,1),repmat("accepted",n,1),d,ones(n,1), ...
    'VariableNames',{'time_sec','local_sec','segment','pair','status','delay_sec','peak_r'});
fit = fit_physiology_alignment(w,12000,[]);
fit.trigger_mode = "continuous";
fit.review_required = false;
fit.pool.support = "Mastoid";
b = (600:1200:12000)';
y = repmat(direction*11,10,1);
fit.pool.blocks = table(repmat("Mastoid",10,1),true(10,1),b-500,b+500,ones(10,1),y,y,y,y,y, ...
    'VariableNames',{'pair','selected','start_sec','end_sec','era','delay_ms', ...
    'early_ms','late_ms','first_third_ms','last_third_ms'});
fit.ecg_position = ecg_position_report(w,fit,code,episode,60);
end

function tests = test_calibrate_ecg_offset
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testSignedAdjustmentMovesOnlyIntercept(testCase)
for direction = [-1 1]
    fit = fixture(direction*[7 8 9 8 9 8 7 8]);
    fit.zones = [180 220 .04;440 462 -.02];
    fit.restarts = table(490,510,.13,'VariableNames',{'gap_start_sec','gap_end_sec','shift_sec'});
    fit.local_holdout_p95_sec = repmat(.004,4,6);
    result = calibrate_ecg_offset(fit,table());
    c = result.ecg_calibration;
    verifyEqual(testCase,c.adjustment_ms,direction*8)
    verifyEqual(testCase,c.source,"Mastoid")
    verifyGreaterThan(testCase,min(c.first_gain_ms,c.last_gain_ms),6)
    t = [0 180 200 220 459 490 510 800];
    verifyEqual(testCase,physiology_delay(result,t), ...
        physiology_delay(fit,t)+direction*.008,'AbsTol',1e-12)
    verifyEqual(testCase,rmfield(result,{'offset_sec','ecg_calibration'}),rmfield(fit,'offset_sec'))
    verifyError(testCase,@() calibrate_ecg_offset(result,table()),'calibrate_ecg_offset:AlreadyEvaluated')
end
end

function testClockMustAlreadyBeApproved(testCase)
fit = fixture(-8*ones(1,8));
fit.review_required = true;
verifyEqual(testCase,calibrate_ecg_offset(fit,table()),fit)
fit.review_required = false;
fit.reference = "Mastoid";
verifyEqual(testCase,calibrate_ecg_offset(fit,table()),fit)
end

function testSmallBriefReversingAndChangingBiasStayUnadjusted(testCase)
for d = {8,ones(1,8),[-3 -4 -3 -3 -5 -3 5 6], ...
        [-14 -14 -14 -14 -6 -6 -6 -6],[-3 -3 -3 -3 -6 -6 -6 -6]}
    fit = fixture(d{1});
    result = calibrate_ecg_offset(fit,table());
    verifyEqual(testCase,result.offset_sec,fit.offset_sec)
    verifyEqual(testCase,result.ecg_calibration.adjustment_ms,0)
end
end

function testPriorityAndIndependentVeto(testCase)
fit = fixture(-8*ones(1,8));
eye = fixture(-7*ones(1,8));
eye.pool.blocks.pair(:) = "EOG_M2";
fit.pool.blocks = [eye.pool.blocks;fit.pool.blocks];
fit.pool.support = ["EOG_M2" "Mastoid"];
result = calibrate_ecg_offset(fit,table());
verifyEqual(testCase,result.ecg_calibration.adjustment_ms,-8)
fit.pool.blocks.last_third_ms(1:8) = 2;
result = calibrate_ecg_offset(fit,table());
verifyEqual(testCase,result.offset_sec,fit.offset_sec)
fit.pool.blocks.selected(1:8) = false;
fit.pool.support = "Mastoid";
result = calibrate_ecg_offset(fit,table());
verifyEqual(testCase,result.ecg_calibration.adjustment_ms,-8)
eye.pool.support = "EOG_M2";
result = calibrate_ecg_offset(eye,table());
verifyEqual(testCase,result.ecg_calibration.adjustment_ms,-7)
end

function testOtherOrdinarySupportCanVeto(testCase)
fit = fixture(-8*ones(1,8));
fit.support = ["ECG" "EOG_bipolar"];
w = table("EOG_bipolar","accepted",120,physiology_delay(fit,120), ...
    'VariableNames',{'pair','status','time_sec','delay_sec'});
result = calibrate_ecg_offset(fit,w);
verifyEqual(testCase,result.offset_sec,fit.offset_sec)
end

function testSmallEraCannotBeOutvoted(testCase)
fit = fixture([-8 -8 -8 -8 -8 -8 -8 -2]);
fit.pool.blocks.era(end) = 2;
fit.pool.blocks.last_third_ms(:) = -7;
result = calibrate_ecg_offset(fit,table());
verifyEqual(testCase,result.offset_sec,fit.offset_sec)
verifyTrue(testCase,contains(result.ecg_calibration.reason,"clinical interval 2"))
end

function testPreserveOriginalSafetyMargins(testCase)
fit = fixture(8*ones(1,8));
fit.boundary_errors_sec = [-.008; .008];
result = calibrate_ecg_offset(fit,table());
verifyEqual(testCase,result.offset_sec,fit.offset_sec)
fit.boundary_errors_sec = [-.008; .002];
result = calibrate_ecg_offset(fit,table());
verifyEqual(testCase,result.ecg_calibration.adjustment_ms,8)
fit.local_holdout_p95_sec = repmat(.008,4,3);
result = calibrate_ecg_offset(fit,table());
verifyEqual(testCase,result.offset_sec,fit.offset_sec)
fit = rmfield(fit,'local_holdout_p95_sec');
fit.offset_sec = physiology_search_seconds()-.06;
fit.zones = [120 150 .005;250 280 -.005];
result = calibrate_ecg_offset(fit,table());
verifyEqual(testCase,result.offset_sec,fit.offset_sec)
end

function testFullBipolarSupportIsEligibleOnlyForECGCalibration(testCase)
fit = fixture(-8*ones(1,8));
fit.pair_status = ["insufficient coverage";"eligible";"eligible";"failed stability"];
verifyEqual(testCase,pooled_physiology_pairs(fit),["EOG_M2" "EOG_bipolar"])
fit.reference = "Mastoid";
verifyEqual(testCase,pooled_physiology_pairs(fit),"EOG_M2")
end

function fit = fixture(delays)
fit.reference = "ECG";
fit.support = "ECG";
fit.partial_support = strings(1,0);
fit.review_required = false;
fit.offset_sec = .42;
fit.drift_sec_per_sec = 2e-6;
fit.usable_sec = [0 800];
fit.pair_names = physiology_pairs();
fit.held_out_p95_sec = repmat(.004,4,1);
fit.pool.support = "Mastoid";
d = delays(:);
n = numel(d);
edges = linspace(0,800,n+1)';
fit.pool.blocks = table(repmat("Mastoid",n,1),true(n,1),edges(1:end-1)+1, ...
    edges(2:end)-1,d,d-1,d+1,repmat(d(1),n,1),repmat(d(end),n,1), ...
    'VariableNames',{'pair','selected','start_sec','end_sec','delay_ms', ...
    'early_ms','late_ms','first_third_ms','last_third_ms'});
fit.pool.blocks.era = ones(n,1);
end

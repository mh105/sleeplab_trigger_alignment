function tests = test_rapid_boundary_drift
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function p = example(edge,z)
p.edge = edge;
p.interval_sec = [0 960];
if edge=="end", p.interval_sec = [13440 14400]; end
p.candidate = table(1,mean(p.interval_sec),'VariableNames',{'segment','center_sec'});
for width = [10 20]
    t = (p.interval_sec(1)+width:width:p.interval_sec(2)-width)';
    y = .28+4e-6*t;
    if z(2)>z(1)
        y = y+z(3)*min(1,max(0,(t-z(1))/(z(2)-z(1))));
    else
        y = y+z(3)*(t>=z(1));
    end
    w = table(t,y,repmat("Mastoid",size(t)),ones(size(t)),repmat("accepted",size(t)), ...
        'VariableNames',{'time_sec','delay_sec','pair','peak_r','status'});
    p.("windows"+width) = w;
end
p.beats = w([],:);
end

function testBothDirectionsAtBothRecordingBoundaries(testCase)
for edge = ["start" "end"]
    for delta = [.011 -.012]
        z = [0 300 delta];
        if edge=="end", z = [14100 14400 delta]; end
        p = select_drift_evidence(example(edge,z));
        assertNotEmpty(testCase,p)
        verifyEqual(testCase,p.status,"accepted",p.reason)
        verifyEqual(testCase,p.fit.zone(1:2),z(1:2),'AbsTol',1)
        verifyEqual(testCase,p.fit.zone(3),delta,'AbsTol',.0002)
        verifyEqual(testCase,p.fit.baseline(1),.28,'AbsTol',.001)
        verifyEqual(testCase,p.fit.baseline(2),4e-6,'AbsTol',.1e-6)
        verifyEqual(testCase,p.fit.rates.status,"consistent")
        verifyTrue(testCase,all(sign(p.fit.rates.ppm)==sign(delta)))
        verifyLessThan(testCase,p.fit.cv_mae_sec(1),min(p.fit.cv_mae_sec(2:3)))
    end
end
end

function testRequireCorroborationWhenAvailable(testCase)
p = example("start",[0 300 .011]);
other = p.windows10;
other.pair(:) = "EOG_M2";
other.delay_sec = other.delay_sec+.003;
p.windows10 = [p.windows10;other];
out = select_drift_evidence(p);
verifyEqual(testCase,out.corroborating_pairs,"EOG_M2")
p.windows10.delay_sec(p.windows10.pair=="EOG_M2") = .283+4e-6*other.time_sec;
out = select_drift_evidence(p);
verifyEqual(testCase,out.status,"review")
verifyFalse(testCase,out.allow_retention)
end

function testNotOrdinarySmallStepOrInterior(testCase)
for z = [0 300 0; 0 300 .007; 0 820 .013; 150 150 .023; 180 480 .020]'
    verifyEmpty(testCase,select_drift_evidence(example("start",z')))
end
p = example("end",[14100 14400 -.011]);
p.windows10.status(p.windows10.time_sec>14300) = "bad signal";
p.windows20.status(p.windows20.time_sec>14300) = "bad signal";
verifyEmpty(testCase,select_drift_evidence(p))
end

function testRecordingFitAndDelivery(testCase)
zones = [0 300 .011;14100 14400 -.012];
edges = ["start" "end"];
t = (30:60:14370)';
model = struct('offset_sec',.28,'drift_sec_per_sec',4e-6,'zones',zones);
w = table(t,physiology_delay(model,t),ones(size(t)),repmat("Mastoid",size(t)), ...
    repmat("accepted",size(t)),ones(size(t)), ...
    'VariableNames',{'time_sec','delay_sec','segment','pair','status','peak_r'});
b = w;
b.pair(:) = "EOG_M2";
w = sortrows([w;b],'time_sec');
w.local_sec = w.time_sec;
c = struct('start_sec',0,'duration_sec',14400,'usable_sec',[0 14400]);
for i = 1:2
    p = example(edges(i),zeros(1,3));
    for width = [10 20]
        key = "windows"+width;
        p.(key).delay_sec = physiology_delay(model,p.(key).time_sec);
    end
    probes{i} = select_drift_evidence(p); %#ok<AGROW>
    assertNotEmpty(testCase,probes{i})
end
fit = fit_recording_drift(w,c,fliplr(probes),"continuous");
verifyEqual(testCase,fit.zone_probes,[2 1])
verifyEqual(testCase,fit.zones(:,3),zones(:,3),'AbsTol',.0002)
verifyEqual(testCase,fit.drift_sec_per_sec,4e-6,'AbsTol',.1e-6)
for i = 1:2
    p = probes{i};
    a = p.before;
    a.delay_sec = a.delay_sec-physiology_delay(fit,a.time_sec);
    a.status(a.time_sec<70 | a.time_sec>14330) = "edge";
    [report,issue,confirmed] = verify_boundary_drift(p,a,fit.zones(i,:),fit);
    verifyEmpty(testCase,issue)
    verifyEqual(testCase,report.status,repmat("verified",4,1))
    verifyTrue(testCase,issorted(confirmed.time_sec))
    bad = a;
    bad.status(abs(bad.time_sec-zones(i,3-i))<60) = "weak";
    [~,issue] = verify_boundary_drift(p,bad,fit.zones(i,:),fit);
    verifyEqual(testCase,issue.identifier,'verify_drift_zone:InsufficientEvidence')
    f = min(1,max(0,(a.time_sec-zones(i,1))/300));
    a.delay_sec = .008*(f-.5);
    [~,issue] = verify_boundary_drift(p,a,fit.zones(i,:),fit);
    verifyEqual(testCase,issue.identifier,'verify_drift_zone:ResidualChange')
end
end

function testOpeningFailuresUseForwardCoordinates(testCase)
z = [0 300 .011];
p = example("start",z);
p.before = p.windows10;
p.width_sec = 10;
clock = struct('offset_sec',.28,'drift_sec_per_sec',4e-6,'zones',z);
a = p.before;
a.delay_sec(:) = 0;
a.status(abs(a.time_sec-300)<=10) = "weak";
[~,issue] = verify_boundary_drift(p,a,z,clock);
verifyEqual(testCase,issue.identifier,'verify_drift_zone:InsufficientEvidence')
verifySubstring(testCase,issue.message,'0.00–300.00 s lacks confirmed observations in end.')
a.status(:) = "accepted";
a.delay_sec(a.time_sec<=240) = .020;
[~,issue] = verify_boundary_drift(p,a,z,clock);
verifyEqual(testCase,issue.identifier,'verify_drift_zone:ResidualDelay')
verifySubstring(testCase,issue.message,'0.00–300.00 s exceeds the delivered delay limits in head, interior.')
a.delay_sec = .007*(a.time_sec>=340);
[~,issue] = verify_boundary_drift(p,a,z,clock);
verifyEqual(testCase,issue.identifier,'verify_drift_zone:ResidualChange')
verifySubstring(testCase,issue.message,'0.00–300.00 s retains a +7.00 ms change')
end

function testTwoMinuteECGChangeWithFilterGuard(testCase)
for edge = ["start" "end"]
    z = [0 120 .014];
    if edge=="end", z = [14280 14400 .014]; end
    p = example(edge,z);
    t = (p.interval_sec(1)+4:1:p.interval_sec(2)-4)';
    model = struct('offset_sec',.28,'drift_sec_per_sec',4e-6,'zones',z);
    bias = .012;
    p.before = table(t,physiology_delay(model,t)+bias,ones(size(t)),repmat("accepted",size(t)), ...
        'VariableNames',{'time_sec','delay_sec','peak_r','status'});
    p.width_sec = .25;
    p.position_bias_sec = bias;
    after = p.before(t>=64 & t<=14336,:);
    after.delay_sec(:) = bias;
    [report,issue,confirmed] = verify_boundary_drift(p,after,z,model);
    verifyEmpty(testCase,issue)
    verifyEqual(testCase,report.status,repmat("verified",4,1))
    verifyEqual(testCase,confirmed.raw_delay_sec,repmat(bias,height(confirmed),1))
    verifyEqual(testCase,confirmed.delay_sec,zeros(height(confirmed),1))
    % A real timing error cannot be absorbed by the fixed prediction.
    after.delay_sec(:) = bias+.021;
    [~,issue] = verify_boundary_drift(p,after,z,model);
    verifyEqual(testCase,issue.identifier,'verify_drift_zone:ResidualDelay')
end
end

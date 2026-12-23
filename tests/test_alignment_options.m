function tests = test_alignment_options
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fileparts(fileparts(mfilename('fullpath'))))
end

function testNoPhysiologyOrTriggerModeSwitch(testCase)
verifyEqual(testCase,nargin(@align_recordings),4)
end

function testOldTriggerPositionExplainsNewOrderBeforeLoading(testCase)
verifyError(testCase,@() align_recordings('unused','TcPPG'), ...
    'align_recordings:ArgumentOrder')
verifyError(testCase,@() align_recordings('unused',"auto",{'C3','LL5'}), ...
    'align_recordings:ArgumentOrder')
verifyError(testCase,@() align_recordings('unused',[],{'C3','LL5'}), ...
    'align_recordings:ArgumentOrder')
end

function testInvalidUsableRangeStopsBeforeLoadingTheRecording(testCase)
for bad = {false,true,'report',"bad",["auto","full"],{},[],0,[-1 3],[2 2], ...
        [3 2],[1;2],[1 3 4],[0 NaN],[0 Inf],[1i 3],[0 1; 3 1]}
    verifyError(testCase,@() align_recordings('unused',{},'auto',bad{1}), ...
        'align_recordings:InvalidUsableRange')
end
verifyError(testCase,@() align_recordings('unused',{'C3','LL5'},'TcPPG',false), ...
    'align_recordings:InvalidUsableRange')
end

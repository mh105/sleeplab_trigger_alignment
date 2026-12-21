function tests = test_alignment_options
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fileparts(fileparts(mfilename('fullpath'))))
end

function testInvalidModeStopsBeforeLoadingTheRecording(testCase)
for invalid = {true, [], 'unknown', "app", ["apply","report"], {'off'}}
    verifyError(testCase,@() align_recordings('unused','auto',{},'auto',invalid{1}),...
        'align_recordings:InvalidPhysiologyMode')
end
end

function testInvalidUsableRangeStopsBeforeLoadingTheRecording(testCase)
for bad = {false,true,'report',"bad",["auto","full"],{},[],0,[-1 3],[2 2], ...
        [3 2],[1;2],[1 3 4],[0 NaN],[0 Inf],[1i 3],[0 1; 3 1]}
    verifyError(testCase,@() align_recordings('unused','auto',{},bad{1}), ...
        'align_recordings:InvalidUsableRange')
end
end

function testRangeAcceptsTextAndSecondsBeforeValidatingMode(testCase)
for value = {'Auto',"auto","FULL",'full',[0 7200],[60 7200; 0 3600]}
    verifyError(testCase,@() align_recordings('unused','auto',{},value{1},'invalid'), ...
        'align_recordings:InvalidPhysiologyMode')
end
end

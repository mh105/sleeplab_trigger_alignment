function tests = test_alignment_options
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fileparts(fileparts(mfilename('fullpath'))))
end

function testInvalidModeStopsBeforeLoadingTheRecording(testCase)
for invalid = {true, [], 'unknown', "app", ["apply","report"], {'off'}}
    verifyError(testCase,@() align_recordings('unused','Auto',{},false,invalid{1}),...
        'align_recordings:InvalidPhysiologyMode')
end
end

function testModeCannotReplaceBoundFlag(testCase)
verifyError(testCase,@() align_recordings('unused','Auto',{},'report'), ...
    'align_recordings:InvalidBoundFlag')
end

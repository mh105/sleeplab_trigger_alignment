function tests = test_stage_alignment_diagnostics
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function setup(testCase)
fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
testCase.TestData.folder = fixture.Folder;
testCase.TestData.out = fullfile(fixture.Folder,'sas_001_diagnostics_20261229_133401.h5');
end

function testCompletePublishesLastUpdatesOnly(testCase)
d = testCase.TestData;
[base,ranges,publish] = stage_alignment_diagnostics(d.folder,'sas_001','20261229_133401');
guard = onCleanup(@() publish('partial'));
old = fullfile(d.folder,'sas_001_physiology_20261228_100000_windows.csv');
writetable(table(12,'VariableNames',{'value'}),old)
writetable(table(1,'VariableNames',{'segment'}),ranges)
recording_fit = struct('reference','Mastoid');
save([base '.mat'],'recording_fit')
delivery = 42;
save([base '.mat'],'delivery','-append')
writetable(table(1,23,'VariableNames',{'segment','first_usable_edf_sample'}),ranges)
verifyFalse(testCase,isfile(d.out))
publish('complete')
clear guard
verifyEqual(testCase,string(h5readatt(d.out,'/','stage')),"complete")
verifyEqual(testCase,h5read(d.out,'/usable_range/first_usable_edf_sample'),23)
verifyFalse(testCase,isfolder(fileparts(base)))
verifyTrue(testCase,isfile(old))
verifyEqual(testCase,numel(dir(fullfile(d.folder,'*.h5'))),1)
verifyEqual(testCase,numel(dir(fullfile(d.folder,'*.csv'))),1)
verifyEmpty(testCase,dir(fullfile(d.folder,'*.mat')))
end

function testErrorWithOnlyRangePreservesPartialReport(testCase)
d = testCase.TestData;
verifyError(testCase,@() fail_early(d.folder,true),'test:ReviewRequired')
verifyEqual(testCase,string(h5readatt(d.out,'/','stage')),"partial")
verifyEqual(testCase,h5read(d.out,'/usable_range/segment'),1)
verifyEmpty(testCase,dir(fullfile(d.folder,'*.csv')))
end

function testErrorBeforeDiagnosticsLeavesNothing(testCase)
d = testCase.TestData;
verifyError(testCase,@() fail_early(d.folder,false),'test:ReviewRequired')
files = dir(d.folder);
verifyEmpty(testCase,setdiff({files.name},{'.','..'}))
end

function fail_early(folder,write_range)
[~,ranges,publish] = stage_alignment_diagnostics(folder,'sas_001','20261229_133401');
guard = onCleanup(@() publish('partial'));
if write_range, writetable(table(1,'VariableNames',{'segment'}),ranges), end
error('test:ReviewRequired','Simulated early alignment failure.')
end

function testIncompletePublicationLeavesRecoverableReports(testCase)
d = testCase.TestData;
[~,ranges,publish] = stage_alignment_diagnostics(d.folder,'sas_001','20261229_133401');
guard = onCleanup(@() publish('partial'));
writetable(table(1,'VariableNames',{'segment'}),ranges)
state = warning('off','align_recordings:DiagnosticsRetained');
restore = onCleanup(@() warning(state));
verifyError(testCase,@() publish('complete'),'align_recordings:MissingDiagnostics')
clear guard
verifyFalse(testCase,isfile(d.out))
verifyTrue(testCase,isfile(ranges))
end

function testExistingRunProtected(testCase)
d = testCase.TestData;
fid = fopen(d.out,'w');
fprintf(fid,'prior');
fclose(fid);
verifyError(testCase,@() stage_alignment_diagnostics(d.folder,'sas_001','20261229_133401'), ...
    'align_recordings:DiagnosticsExist')
verifyEqual(testCase,fileread(d.out),'prior')
end

function testWriterFailurePreservesOriginalErrorAndReport(testCase)
d = testCase.TestData;
state = warning('off','align_recordings:DiagnosticsRetained');
restore = onCleanup(@() warning(state));
verifyError(testCase,@() fail_after_collision(d),'test:ReviewRequired')
verifyEqual(testCase,fileread(d.out),'concurrent run')
stage = dir(fullfile(d.folder,'.alignment-*'));
assertEqual(testCase,numel(stage),1)
verifyTrue(testCase,isfile(fullfile(d.folder,stage.name,'sas_001_usable_range_20261229_133401.csv')))
end

function fail_after_collision(d)
[~,ranges,publish] = stage_alignment_diagnostics(d.folder,'sas_001','20261229_133401');
guard = onCleanup(@() publish('partial'));
writetable(table(1,'VariableNames',{'segment'}),ranges)
fid = fopen(d.out,'w');
fprintf(fid,'concurrent run');
fclose(fid);
error('test:ReviewRequired','Simulated early alignment failure.')
end

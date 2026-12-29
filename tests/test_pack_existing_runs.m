function tests = test_pack_existing_runs
tests = functiontests(localfunctions);
end

function setupOnce(~)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'helper_functions'),fullfile(root,'diagnostics'))
end

function testStageSelectedCompletedRuns(testCase)
fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
root = fixture.Folder;
subject = ["sas_001";"sas_001"];
run = ["20261229_120000";"20261230_120000"];
runs = table(subject,run);
d = fullfile(root,'sas_001','clinical');
mkdir(d)
fit = struct('reference','ECG');
for k=1:2
    writetable(table(k),fullfile(d,"sas_001_usable_range_"+run(k)+".csv"))
    save(fullfile(d,"sas_001_physiology_"+run(k)+".mat"),'fit')
end
write_log(d,run(1))
verifyError(testCase,@() pack_existing_runs(root,runs,root),'pack_existing_runs:Incomplete')
verifyEmpty(testCase,dir(fullfile(root,'*.h5')))
write_log(d,run(2))
files = pack_existing_runs(root,runs,root);
verifyEqual(testCase,numel(files),2)
for k = 1:2
    verifyEqual(testCase,h5read(files(k),'/usable_range/k'),k)
    verifyEqual(testCase,numel(h5info(files(k),'/matlab').Datasets),1)
end
verifyEqual(testCase,numel(dir(fullfile(d,'sas*'))),6)
verifyError(testCase,@() pack_existing_runs(root,runs,root),'pack_existing_runs:Collision')
runs.subject(1) = "../unsafe";
verifyError(testCase,@() pack_existing_runs(root,runs,root),'pack_existing_runs:Manifest')
end

function write_log(folder,stamp)
fid = fopen(fullfile(folder,"sas_001_alignment_"+stamp+".log"),'w');
fprintf(fid,'Alignment complete.\n');
fclose(fid);
end

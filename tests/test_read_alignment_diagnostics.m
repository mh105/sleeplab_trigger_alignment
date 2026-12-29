function tests = test_read_alignment_diagnostics
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
folder = tempname;
if ismac, folder = tempname('/tmp'); end
mkdir(folder)
testCase.addTeardown(@rmdir,folder,'s')
subject = 'sas_002';
stamp = '20261228_214044';
prefix = [subject '_physiology_' stamp];
file = fullfile(folder,[subject '_diagnostics_' stamp '.h5']);
source = fullfile(folder,'source');
mkdir(source)
windows = table([0;10;20],["Mastoid";"ECG";"EOG_M2"],[0.125;NaN;-0.25], ...
    ["accepted";"bad, noisy";"accepted"],'VariableNames',{'time_sec','pair','delay_sec','status'});
limits = table(102431,2283476,'VariableNames',{'first_usable_edf_sample','last_usable_edf_sample'});
writetable(windows,fullfile(source,[prefix '_windows.csv']))
writetable(windows(1,:),fullfile(source,[prefix '_seg01.csv']))
writetable(windows([],[2 4]),fullfile(source,[prefix '_seg01_interruptions.csv']))
writetable(limits,fullfile(source,[subject '_usable_range_' stamp '.csv']))
recording_fit = struct('reference',"Mastoid",'windows',windows);
save(fullfile(source,[prefix '.mat']),'recording_fit')
save(fullfile(source,[prefix '_seg01.mat']),'windows')
write_alignment_diagnostics(source,subject,stamp,file,'complete')
testCase.TestData = struct('folder',folder,'source',source,'prefix',prefix,'file',file, ...
    'windows',windows,'limits',limits);
end

function testQueryOneTableAtATime(testCase)
x = testCase.TestData;
verifyEqual(testCase,read_alignment_diagnostics(x.file,'/recording/windows'),x.windows)
verifyEqual(testCase,read_alignment_diagnostics(x.file,"/segments/01/windows"),x.windows(1,:))
verifyEqual(testCase,read_alignment_diagnostics(x.file,'/usable_range'),x.limits)
rows = read_alignment_diagnostics(x.file,'/segments/01/interruptions');
verifyEqual(testCase,size(rows),[0 2])
verifyEqual(testCase,rows.Properties.VariableNames,{'pair','status'})
end

function testRestoreExactOriginalsAndRefuseExistingDirectory(testCase)
x = testCase.TestData;
out = fullfile(x.folder,'extracted');
paths = extract_alignment_diagnostics(x.file,out);
verifyEqual(testCase,numel(paths),6)
verifyError(testCase,@() extract_alignment_diagnostics(x.file,out), ...
    'extract_alignment_diagnostics:Destination')
for k = 1:numel(paths)
    [~,stem,ext] = fileparts(paths(k));
    verifyEqual(testCase,read_bytes(paths(k)),read_bytes(fullfile(x.source,stem+ext)))
end
saved = load(fullfile(out,[x.prefix '.mat']),'recording_fit');
verifyEqual(testCase,saved.recording_fit.windows,x.windows)
end

function testChecksumFailureLeavesNoPartialFiles(testCase)
x = testCase.TestData;
bad = fullfile(x.folder,'corrupt.h5');
copyfile(x.file,bad)
h5writeatt(bad,['/source_csv/' x.prefix '_windows.csv'],'sha256',repmat('0',1,64))
out = fullfile(x.folder,'corrupt');
verifyError(testCase,@() extract_alignment_diagnostics(bad,out), ...
    'extract_alignment_diagnostics:Checksum')
verifyFalse(testCase,isfolder(out))
end

function testUnexpectedPathRefused(testCase)
x = testCase.TestData;
bad = fullfile(x.folder,'nested.h5');
copyfile(x.file,bad)
h5create(bad,'/source_csv/subdir/file.csv',1,'Datatype','uint8')
out = fullfile(x.folder,'nested');
verifyError(testCase,@() extract_alignment_diagnostics(bad,out), ...
    'extract_alignment_diagnostics:Name')
verifyFalse(testCase,isfolder(out))
end

function testUnsupportedVersionRefused(testCase)
x = testCase.TestData;
bad = fullfile(x.folder,'unsupported.h5');
copyfile(x.file,bad)
h5writeatt(bad,'/','schema_version',2)
verifyError(testCase,@() read_alignment_diagnostics(bad,'/recording/windows'), ...
    'read_alignment_diagnostics:Schema')
verifyError(testCase,@() extract_alignment_diagnostics(bad,fullfile(x.folder,'other')), ...
    'extract_alignment_diagnostics:Schema')
end

function bytes = read_bytes(path)
fid = fopen(path,'rb');
cleanup = onCleanup(@() fclose(fid));
bytes = fread(fid,Inf,'*uint8');
end

function tests = test_write_alignment_diagnostics
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function setup(testCase)
fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
s = 'sas_001';
stamp = '20261229_010203';
testCase.TestData = struct('folder',fixture.Folder,'s',s,'stamp',stamp, ...
    'prefix',fullfile(fixture.Folder,[s '_physiology_' stamp]), ...
    'out',fullfile(fixture.Folder,[s '_diagnostics_' stamp '.h5']));
end

function testTextPrecisionAndFinality(testCase)
d = testCase.TestData;
pair = repmat(["abc";"Mastoid";""],15,1);
note = repmat(["ü";"label, label";"end  "],15,1);
delay_sec = [NaN;Inf;-Inf;(4:45)'];
windows = table(pair,note,delay_sec);
writetable(windows,[d.prefix '_windows.csv'])
writetable(windows(1,:),[d.prefix '_zone01_delivery.csv'])
write_alignment_diagnostics(d.folder,d.s,d.stamp,d.out,'partial')
verifyEqual(testCase,read_alignment_diagnostics(d.out,'recording/windows'),windows)
verifyEqual(testCase,h5read(d.out,'/recording/zone01_delivery/delay_sec'),NaN)
verifyEqual(testCase,string(h5readatt(d.out,'/recording/windows/pair','storage')),"fixed")
verifyEqual(testCase,string(h5readatt(d.out,'/recording/windows/note','storage')),"variable")
verifyError(testCase,@() write_alignment_diagnostics(d.folder,d.s,d.stamp,d.out,'partial'), ...
    'alignment:DiagnosticExists')
verifyTrue(testCase,isfile([d.prefix '_windows.csv']))
end

function testInvalidTablePreservesOriginals(testCase)
d = testCase.TestData;
writetable(table(1,'VariableNames',{'delay_sec'}),[d.prefix '_windows.csv'])
malformed = [d.prefix '_delivered.csv'];
fid = fopen(malformed,'w');
fprintf(fid,'pair,pair\nMastoid,Mastoid\n');
fclose(fid);
verifyError(testCase,@() write_alignment_diagnostics(d.folder,d.s,d.stamp,d.out,'complete'), ...
    'alignment:DiagnosticHeader')
verifyTrue(testCase,isfile(malformed))
verifyEmpty(testCase,dir(fullfile(d.folder,'*.h5')))
end

function testNoOtherSubjectOrRun(testCase)
d = testCase.TestData;
writetable(table(2,'VariableNames',{'count'}),[d.prefix '_windows.csv'])
for s = {'sas_005','sas_001'}
    verifyError(testCase,@() write_alignment_diagnostics(d.folder,s{1}, ...
        '20261229_010204',d.out,'complete'),'alignment:NoDiagnostics')
end
verifyFalse(testCase,isfile(d.out))
end

function testSHA256KnownText(testCase)
verifyEqual(testCase,alignment_sha256(uint8('abc')), ...
    'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad')
end

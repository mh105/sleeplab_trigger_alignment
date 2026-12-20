function tests = test_verify_acquisition_dates
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'helper_functions'))
end

function setup(testCase)
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
testCase.TestData.cnt = fullfile(folder.Folder, 'test_sleep.cnt');
testCase.TestData.edf = fullfile(folder.Folder, 'test.edf');
end

function testSameDayDifferentTimesAndOddChunkPadding(testCase)
d = testCase.TestData;
write_cnt(d.cnt, 'RF64', sprintf('[StartDate]\n46169.895810185182\n[StartFraction]\n0.0114069\n'))
write_edf(d.edf, '27.05.26')
verify_acquisition_dates(d.cnt, d.edf)
end

function testRepeatNightRejected(testCase)
d = testCase.TestData;
write_cnt(d.cnt, 'RF64', sprintf('[StartDate]\n46169.895810185182\n[StartFraction]\n0.0114069\n'))
write_edf(d.edf, '31.03.26')
verifyError(testCase, @() verify_acquisition_dates(d.cnt, d.edf), ...
    'verify_acquisition_dates:DateMismatch')
end

function testExactCalendarDayRequiredAcrossMidnight(testCase)
d = testCase.TestData;
write_cnt(d.cnt, 'RIFF', sprintf('[StartDate]\r\n46169.99998842593\r\n[StartFraction]\r\n9.0e-1\r\n'))
write_edf(d.edf, '28.05.26')
verifyError(testCase, @() verify_acquisition_dates(d.cnt, d.edf), ...
    'verify_acquisition_dates:DateMismatch')
write_edf(d.edf, '27.05.26')
verify_acquisition_dates(d.cnt, d.edf)
end

function testDateIncludesYear(testCase)
d = testCase.TestData;
write_cnt(d.cnt, 'RF64', sprintf('[StartDate]\n46169\n[StartFraction]\n0\n'))
write_edf(d.edf, '27.05.25')
verifyError(testCase, @() verify_acquisition_dates(d.cnt, d.edf), ...
    'verify_acquisition_dates:DateMismatch')
end

function testMissingFilesCannotBypassCheck(testCase)
d = testCase.TestData;
verifyError(testCase, @() verify_acquisition_dates(d.cnt, d.edf), ...
    'verify_acquisition_dates:OpenFailed')
write_cnt(d.cnt, 'RF64', sprintf('[StartDate]\n46169\n[StartFraction]\n0\n'))
verifyError(testCase, @() verify_acquisition_dates(d.cnt, d.edf), ...
    'verify_acquisition_dates:OpenFailed')
end

function testInvalidEDFDate(testCase)
d = testCase.TestData;
write_cnt(d.cnt, 'RF64', sprintf('[StartDate]\n46169\n[StartFraction]\n0\n'))
for raw = {'        ', '31.02.26', '27/05/26'}
    write_edf(d.edf, raw{1})
    verifyError(testCase, @() verify_acquisition_dates(d.cnt, d.edf), ...
        'verify_acquisition_dates:InvalidEDFDate')
end
end

function testMissingOrInvalidCNTDate(testCase)
d = testCase.TestData;
write_edf(d.edf, '27.05.26')
for raw = {'', 'NaN', 'Inf', 'invalid', sprintf('46169\n[StartDate]\n46112')}
    write_cnt(d.cnt, 'RF64', sprintf('[StartDate]\n%s\n[StartFraction]\n0\n', raw{1}))
    verifyError(testCase, @() verify_acquisition_dates(d.cnt, d.edf), ...
        'verify_acquisition_dates:InvalidCNTDate')
end
end

function testTruncatedCNT(testCase)
d = testCase.TestData;
write_edf(d.edf, '27.05.26')
fid = fopen(d.cnt, 'wb', 'ieee-le');
fwrite(fid, 'RF64', 'uint8');
fwrite(fid, 2^34, 'uint64');
fwrite(fid, 'CNT ', 'uint8');
fclose(fid);
verifyError(testCase, @() verify_acquisition_dates(d.cnt, d.edf), ...
    'verify_acquisition_dates:InvalidCNT')
end

function write_edf(filename, date)
fid = fopen(filename, 'wb');
cleanup = onCleanup(@() fclose(fid));
fwrite(fid, [repmat(' ', 1, 168) date '00.00.01' repmat(' ', 1, 72)], 'uint8');
end

function write_cnt(filename, format, info)
fid = fopen(filename, 'wb', 'ieee-le');
cleanup = onCleanup(@() fclose(fid));
if strcmp(format, 'RF64')
    size_type = 'uint64';
else
    size_type = 'uint32';
end
fwrite(fid, format, 'uint8');
fwrite(fid, 0, size_type);
start = ftell(fid);
fwrite(fid, 'CNT ', 'uint8');
% Ignore date-like text inside the signal payload and skip odd-byte padding.
write_chunk(fid, size_type, 'LIST', sprintf('[StartDate]\n46112\n'))
write_chunk(fid, size_type, 'tfh ', 'abc')
write_chunk(fid, size_type, 'info', info)
count = ftell(fid) - start;
fseek(fid, 4, 'bof');
fwrite(fid, count, size_type);
end

function write_chunk(fid, size_type, tag, data)
fwrite(fid, tag, 'uint8');
fwrite(fid, numel(data), size_type);
fwrite(fid, data, 'uint8');
if mod(numel(data), 2)
    fwrite(fid, 0, 'uint8');
end
end

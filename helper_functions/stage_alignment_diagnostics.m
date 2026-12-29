function [recording_base,range_file,publish] = stage_alignment_diagnostics(directory,subject,stamp)
% Stage mutable reports separately from old runs and the original EDF.
% Call publish('complete') before export and publish('partial') on cleanup.
% Only this small workspace is retained by the cleanup callback.
output = fullfile(directory,[subject '_diagnostics_' stamp '.h5']);
assert(~isfile(output) && ~isfolder(output),'align_recordings:DiagnosticsExist', ...
    'An alignment diagnostics file already exists at %s.',output)
% Create an isolated, owner-only directory on the subject filesystem.
tmp = java.nio.file.Files.createTempDirectory(java.io.File(directory).toPath(), ...
    '.alignment-',javaArray('java.nio.file.attribute.FileAttribute',0));
folder = char(tmp.toString());
recording_base = fullfile(folder,[subject '_physiology_' stamp]);
range_file = fullfile(folder,[subject '_usable_range_' stamp '.csv']);
attempted = false;
publish = @finish;

    function finish(stage)
        % Never retry a failed complete write as a partial run on unwind.
        if attempted, return, end
        attempted = true;
        partial = strcmp(stage,'partial');
        try
            if partial
                files = dir(folder);
                if ~any(~[files.isdir])
                    rmdir(folder)
                    return
                end
            else
                assert(isfile(range_file) && isfile([recording_base '.mat']), ...
                    'align_recordings:MissingDiagnostics', ...
                    'Expected both the usable range and the recording-wide fit.')
            end
            write_alignment_diagnostics(folder,subject,stamp,output,stage)
        catch exception
            warning('align_recordings:DiagnosticsRetained', ...
                'Could not save %s diagnostics. Reports retained in %s. %s', ...
                stage,folder,exception.message)
            if ~partial, rethrow(exception), end
            return
        end
        fprintf('Alignment diagnostics (%s) saved to %s\n',stage,output)
        [removed,reason] = rmdir(folder,'s');
        if ~removed
            warning('align_recordings:DiagnosticsCleanup', ...
                'Could not remove diagnostic staging folder %s. %s',folder,reason)
        end
    end
end

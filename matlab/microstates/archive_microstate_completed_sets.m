function saveTable = archive_microstate_completed_sets(ALLEEG, completedFolder, EEG, CURRENTSET)
% archive_microstate_completed_sets.m
% Verification and staged archival of EEGLAB datasets
% containing completed MICROSTATELAB microstate maps and backfit statistics.
% Dependencies: EEGLAB and MICROSTATELAB.

cfg = struct();

if nargin < 2, completedFolder = ''; end
cfg.completedFolder = completedFolder;

cfg.outputSubfolderName = 'microstate_archive';

cfg.createTimestampedRunFolder = true;

cfg.appendOutputSuffix = true;
cfg.outputSuffix = '_microstate_completed';
cfg.maxFilenameBaseLength = 72;

cfg.saveMode = 'onefile';
cfg.allowSaveModeFallback = true;

cfg.saveBackfitCompletedIndividualSets = true;
cfg.saveTemplateMapSets = true;
cfg.saveMapOnlyIndividualSets = false;
cfg.saveDynamicsSets = false;

cfg.minimumNonemptyMSStatsFields = 2;
cfg.requiredMSStatsFieldsForCompleted = {'MSClass','TotalExpVar','MeanDuration','MeanOccurrence','Coverage'};

cfg.requireMSMapsChannelDimensionMatch = true;
cfg.requireFiniteMSMapsValues = true;
cfg.rejectAllZeroMSMaps = true;

cfg.dynamicsNamePatterns = ["_dynamics", "-dynamics", " dynamics"];
cfg.maxDynamicsChannelsForHeuristic = 12;
cfg.allowFitParOnlyDynamicsDetection = false;
cfg.allowNameOnlyDynamicsDetection = false;
cfg.protectValidMSStatsFromDynamicsDetection = true;
cfg.minDynamicsClassLikeChannelLabelFraction = 0.80;

cfg.autoStoreCurrentEEGToALLEEG = true;
cfg.runEegChecksetBeforeSave = true;
cfg.validateMicrostatePayloadAfterEegCheckset = true;
cfg.validateMicrostatePayloadBeforeFinalSave = true;
cfg.validateCompletedFolderExists = true;
cfg.verifyOutputDirectoryWritable = true;

cfg.reloadCheck = true;
cfg.reloadCheckMSInfo = true;
cfg.reloadCheckMetadata = true;
cfg.reloadCheckBasicEEGIdentity = true;
cfg.reloadCheckDataSummary = true;
cfg.maxDataElementsForSummary = 5e7;
cfg.dataSummaryAbsoluteTolerance = 1e-6;
cfg.dataSummaryRelativeTolerance = 1e-10;

cfg.writeXlsxLog = true;

if nargin < 1 || isempty(ALLEEG) || ~isstruct(ALLEEG)
    error('Supply the ALLEEG structure after MICROSTATELAB backfitting.');
end
if nargin == 3
    error('Provide both EEG and CURRENTSET when updating the current dataset.');
end

requiredFunctions = {'pop_saveset', 'pop_loadset', 'eeg_checkset', 'eeg_store'};
[missingFunctions, functionPaths] = resolve_required_function_paths(requiredFunctions);
if ~isempty(missingFunctions)
    error('Missing required EEGLAB function(s): %s', strjoin(missingFunctions, ', '));
end

scriptIdentity = struct();
scriptIdentity.expected_filename = 'archive_microstate_completed_sets.m';
scriptIdentity.actual_mfilename = char(string(mfilename));
scriptIdentity.actual_fullpath_mfilename = char(string(mfilename('fullpath')));

actualFullpath = '';
scriptIdentity.identity_capture_method = 'unresolved';
try
    stackInfo = dbstack('-completenames');
    for iStack = 1:numel(stackInfo)
        if isfield(stackInfo(iStack), 'file') && ~isempty(stackInfo(iStack).file)
            [~, stackBase, stackExt] = fileparts(stackInfo(iStack).file);
            if isempty(scriptIdentity.actual_mfilename) || ...
                    strcmp(stackBase, scriptIdentity.actual_mfilename) || ...
                    strcmp([stackBase stackExt], scriptIdentity.actual_mfilename) || ...
                    strcmp([stackBase stackExt], [scriptIdentity.actual_mfilename '.m'])
                actualFullpath = stackInfo(iStack).file;
                scriptIdentity.identity_capture_method = 'dbstack_completenames_matched_mfilename';
                break;
            end
        end
    end
    if isempty(actualFullpath) && ~isempty(stackInfo) && isfield(stackInfo(1), 'file') && ~isempty(stackInfo(1).file)
        actualFullpath = stackInfo(1).file;
        scriptIdentity.identity_capture_method = 'dbstack_completenames_first_file';
    end
catch
end

if isempty(actualFullpath)
    actualFullpath = scriptIdentity.actual_fullpath_mfilename;
    if ~isempty(actualFullpath)
        scriptIdentity.identity_capture_method = 'mfilename_fullpath';
    end
end

if isempty(actualFullpath) && ~isempty(scriptIdentity.actual_mfilename)
    try
        resolvedScript = which([scriptIdentity.actual_mfilename '.m']);
        if isempty(resolvedScript)
            resolvedScript = which(scriptIdentity.actual_mfilename);
        end
        if ~isempty(resolvedScript)
            actualFullpath = resolvedScript;
            scriptIdentity.identity_capture_method = 'which_mfilename';
        end
    catch
    end
end

if ~isempty(actualFullpath)
    [~, actualScriptBase, actualScriptExt] = fileparts(actualFullpath);
    if isempty(actualScriptExt) && exist([actualFullpath '.m'], 'file') == 2
        actualFullpath = [actualFullpath '.m'];
        [~, actualScriptBase, actualScriptExt] = fileparts(actualFullpath);
    end
    if isempty(actualScriptExt) && ~isempty(actualScriptBase)
        actualScriptExt = '.m';
    end
    scriptIdentity.actual_fullpath = actualFullpath;
    scriptIdentity.actual_filename = [actualScriptBase actualScriptExt];
else
    scriptIdentity.actual_fullpath = '';
    scriptIdentity.actual_filename = scriptIdentity.actual_mfilename;
    if ~isempty(scriptIdentity.actual_filename) && ~endsWith(string(scriptIdentity.actual_filename), ".m", 'IgnoreCase', true)
        scriptIdentity.actual_filename = [scriptIdentity.actual_filename '.m'];
    end
end

scriptIdentity.name_matches_expected = strcmpi(scriptIdentity.actual_filename, scriptIdentity.expected_filename);
if scriptIdentity.name_matches_expected || isempty(scriptIdentity.actual_filename)
    scriptIdentity.name_mismatch_note = '';
else
    scriptIdentity.name_mismatch_note = sprintf(['Script executed from %s, while the intended archival script name is %s. ', ...
        'The executed path is recorded for audit-trail reproducibility.'], ...
        scriptIdentity.actual_filename, scriptIdentity.expected_filename);
end

runtimeInfo = collect_runtime_info(functionPaths, scriptIdentity);

fprintf('\nResolved EEGLAB/MICROSTATELAB-related function paths:\n');
print_struct_paths(functionPaths);

if cfg.autoStoreCurrentEEGToALLEEG && nargin == 4
    [ALLEEG, ~, ~] = try_store_current_eeg_to_alleeg(ALLEEG, EEG, CURRENTSET, cfg);
end

if strlength(string(cfg.completedFolder)) == 0
    startPath = pwd;
    try
        if isfield(ALLEEG(1), 'filepath') && ~isempty(ALLEEG(1).filepath) && exist(ALLEEG(1).filepath, 'dir') == 7
            startPath = ALLEEG(1).filepath;
        end
    catch
    end

    selectedFolder = uigetdir(startPath, 'Select the completed MICROSTATELAB result folder');
    if isequal(selectedFolder, 0)
        error('No output folder was selected.');
    end
    cfg.completedFolder = selectedFolder;
else
    cfg.completedFolder = char(string(cfg.completedFolder));
    if cfg.validateCompletedFolderExists && exist(cfg.completedFolder, 'dir') ~= 7
        error('cfg.completedFolder does not exist or is not a directory: %s', cfg.completedFolder);
    end
end

if any(contains(string(cfg.completedFolder), ["*","?"]))
    error('Archive paths must not contain wildcard characters.');
end
baseOutDir = fullfile(char(string(cfg.completedFolder)), cfg.outputSubfolderName);
if cfg.createTimestampedRunFolder
    stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
    baseOutDir = fullfile(baseOutDir, stamp);
    [ok, message, messageID] = mkdir(baseOutDir);
    if ~ok || ~isempty(messageID)
        error('Cannot create a new archive directory: %s',message);
    end
end

dirs = struct();
dirs.base       = baseOutDir;
dirs.individual = fullfile(baseOutDir, 'individual_sets');
dirs.templates  = fullfile(baseOutDir, 'template_map_sets');
dirs.mapsOnly   = fullfile(baseOutDir, 'individual_maps_only_sets');
dirs.dynamics   = fullfile(baseOutDir, 'dynamics_time_series_sets');
dirs.log        = fullfile(baseOutDir, '_save_log');

make_dir_if_needed(dirs.base);
make_dir_if_needed(dirs.individual);
make_dir_if_needed(dirs.templates);
make_dir_if_needed(dirs.mapsOnly);
make_dir_if_needed(dirs.dynamics);
make_dir_if_needed(dirs.log);

if cfg.verifyOutputDirectoryWritable
    assert_directory_writable(dirs.base);
    assert_directory_writable(dirs.individual);
    assert_directory_writable(dirs.templates);
    assert_directory_writable(dirs.mapsOnly);
    assert_directory_writable(dirs.dynamics);
    assert_directory_writable(dirs.log);
end

fprintf('\nArchiving MICROSTATELAB-completed EEGLAB datasets in:\n%s\n\n', dirs.base);

nSets = numel(ALLEEG);
records = repmat(initialize_save_record(), nSets, 1);
usedOutputPaths = strings(0, 1);

for iSet = 1:nSets
    rec = initialize_save_record();
    rec.Index = iSet;
    rec.SetName = get_eeg_text_field(ALLEEG(iSet), 'setname');
    rec.OriginalFilename = get_eeg_text_field(ALLEEG(iSet), 'filename');
    rec.OriginalFilepath = get_eeg_text_field(ALLEEG(iSet), 'filepath');
    rec.Srate = get_numeric_scalar_field(ALLEEG(iSet), 'srate');
    rec.Channels = get_numeric_scalar_field(ALLEEG(iSet), 'nbchan');
    rec.Pnts = get_numeric_scalar_field(ALLEEG(iSet), 'pnts');
    rec.Trials = get_numeric_scalar_field(ALLEEG(iSet), 'trials');

    try
        info = classify_microstate_set(ALLEEG(iSet), cfg);

        rec.HasMSInfo = info.hasMSInfo;
        rec.HasMSMaps = info.hasMSMaps;
        rec.HasMSStats = info.hasMSStats;
        rec.HasChildren = info.hasChildren;
        rec.IsDynamicsSet = info.isDynamicsSet;
        rec.MapClasses = join_numbers(info.mapClasses);
        rec.StatsClasses = join_numbers(info.statsClasses);
        rec.MapValidation = string(info.mapValidationMessage);
        rec.StatsValidation = string(info.statsValidationMessage);
        rec.DynamicsEvidence = string(strjoin(info.dynamicsEvidence, '; '));

        [doSave, category, outDir, reason] = decide_microstate_set_save(info, cfg, dirs);
        rec.Category = string(category);

        if ~doSave
            rec.Status = "skipped";
            rec.Reason = string(reason);
            records(iSet) = rec;
            fprintf('[%03d/%03d] SKIP  | %s | %s\n', ...
                iSet, nSets, char(rec.SetName), char(rec.Reason));
            continue;
        end

        EEGsave = ALLEEG(iSet);
        [outputName, usedOutputPaths] = build_output_filename( ...
            EEGsave, iSet, outDir, cfg, usedOutputPaths);

        outputPath = fullfile(outDir, outputName);
        rec.OutputDirectory = string(outDir);
        rec.OutputFile = string(outputName);
        rec.OutputPath = string(outputPath);

        assert_output_is_not_source_file(EEGsave, outputPath);

        EEGsave = append_microstate_completed_save_metadata( ...
            EEGsave, cfg, info, category, outputName, outDir, iSet, runtimeInfo);

        expectedInfo = info;

        if cfg.runEegChecksetBeforeSave
            integrityBeforeCheckset = capture_eeg_integrity(EEGsave, cfg);
            EEGsave = eeg_checkset(EEGsave);
            integrityAfterCheckset = capture_eeg_integrity(EEGsave, cfg);
            [checksetOK, checksetMsg] = compare_basic_eeg_identity( ...
                integrityBeforeCheckset, integrityAfterCheckset, cfg);
            rec.EegChecksetCoreIntegrity = string(checksetMsg);
            if ~checksetOK
                error('eeg_checkset changed core EEG identity before save: %s', checksetMsg);
            end

            if ~isfield(cfg, 'validateMicrostatePayloadAfterEegCheckset') || cfg.validateMicrostatePayloadAfterEegCheckset
                checkedInfo = classify_microstate_set(EEGsave, cfg);
                [payloadOK, payloadMsg] = compare_microstate_payload_for_category( ...
                    expectedInfo, checkedInfo, category);
                rec.EegChecksetMicrostatePayload = string(payloadMsg);
                if ~payloadOK
                    error('eeg_checkset changed category-critical MICROSTATELAB payload before save: %s', payloadMsg);
                end
            else
                rec.EegChecksetMicrostatePayload = "not_checked";
            end
        else
            rec.EegChecksetCoreIntegrity = "not_run";
            rec.EegChecksetMicrostatePayload = "not_run";
        end

        expectedIntegrity = capture_eeg_integrity(EEGsave, cfg);

        saveResult = save_set_safely( ...
            EEGsave, outputName, outDir, cfg, expectedInfo, expectedIntegrity, category);

        rec.TempOutputPath = string(saveResult.tempOutputPath);
        rec.SaveStrategy = string(saveResult.saveStrategy);
        rec.SaveModeRequested = string(saveResult.saveModeRequested);
        rec.SaveModeUsed = string(saveResult.saveModeUsed);
        rec.SaveModeFallbackUsed = saveResult.saveModeFallbackUsed;
        rec.ReloadCheck = saveResult.reloadOK;
        rec.ReloadMessage = string(saveResult.reloadMessage);
        rec.MetadataReloadCheck = string(saveResult.metadataCheckMessage);
        rec.BasicIdentityReloadCheck = string(saveResult.basicIdentityCheckMessage);
        rec.DataSummaryReloadCheck = string(saveResult.dataSummaryCheckMessage);
        rec.MSInfoReloadCheck = string(saveResult.msinfoCheckMessage);

        rec.Status = "saved";
        rec.Reason = "";
        records(iSet) = rec;

        fprintf('[%03d/%03d] SAVED | %-36s | %s\n', ...
            iSet, nSets, char(rec.SetName), outputPath);

    catch ME
        rec.Status = "error";
        rec.Reason = string(ME.message);
        rec.ErrorStack = string(format_exception_stack(ME.stack));
        records(iSet) = rec;

        fprintf('[%03d/%03d] ERROR | %s | %s\n', ...
            iSet, nSets, char(rec.SetName), ME.message);
    end
end

saveTable = struct2table(records);
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));

logMatFile  = fullfile(dirs.log, ['microstate_completed_set_save_log_' stamp '.mat']);
logCsvFile  = fullfile(dirs.log, ['microstate_completed_set_save_log_' stamp '.csv']);
logXlsxFile = fullfile(dirs.log, ['microstate_completed_set_save_log_' stamp '.xlsx']);

save(logMatFile, 'records', 'saveTable', 'cfg', 'dirs', 'runtimeInfo', '-v7.3');
writetable(saveTable, logCsvFile);

if cfg.writeXlsxLog
    try
        writetable(saveTable, logXlsxFile, 'Sheet', 'SaveLog');
    catch ME
        warning('MicrostateArchive:XlsxWriteFailed', ...
            'CSV/MAT logs were written, but XLSX log writing failed: %s', ME.message);
    end
end

statusList = [records.Status];
nSaved = sum(statusList == "saved");
nSkipped = sum(statusList == "skipped");
nErrors = sum(statusList == "error");

fprintf('\n========== MICROSTATELAB completed .set archival summary ==========\n');
fprintf('Total ALLEEG sets inspected : %d\n', nSets);
fprintf('Saved                       : %d\n', nSaved);
fprintf('Skipped                     : %d\n', nSkipped);
fprintf('Errors                      : %d\n', nErrors);
fprintf('Output folder               : %s\n', dirs.base);
fprintf('CSV log                     : %s\n', logCsvFile);
fprintf('MAT log                     : %s\n', logMatFile);
if exist(logXlsxFile, 'file') == 2
    fprintf('XLSX log                    : %s\n', logXlsxFile);
end

print_status_breakdown(records, "saved");
print_status_breakdown(records, "skipped");
print_status_breakdown(records, "error");

if nSaved == 0
    error('MicrostateArchive:NoSavedSets', ...
        ['No datasets were saved. The most common reason is that the individual datasets ', ...
         'in ALLEEG do not contain valid EEG.msinfo.MSStats. Archive datasets after ', ...
         'MICROSTATELAB backfitting/quantification and eeg_store.']);
end
if nErrors > 0
    error('MicrostateArchive:IncompleteBatch', 'Review the archive log for failed saves.');
end
end

function make_dir_if_needed(d)
    d = char(string(d));
    if exist(d, 'dir') ~= 7
        [ok, msg] = mkdir(d);
        if ~ok
            error('Could not create output directory: %s | %s', d, msg);
        end
    end
end

function assert_directory_writable(d)
    d = char(string(d));
    if exist(d, 'dir') ~= 7
        error('Directory does not exist: %s', d);
    end

    testPath = [tempname(d) '.tmp'];
    [fid, msg] = fopen(testPath, 'w');
    if fid < 0
        error('Directory is not writable: %s | %s', d, msg);
    end
    cleaner = onCleanup(@() cleanup_file_quietly(testPath));
    fprintf(fid, 'writability test\n');
    fclose(fid);
end

function cleanup_file_quietly(p)
    try
        if exist(p, 'file') == 2
            delete(p);
        end
    catch
    end
end

function [missingFunctions, functionPaths] = resolve_required_function_paths(requiredFunctions)
    missingFunctions = {};
    functionPaths = struct();

    for i = 1:numel(requiredFunctions)
        f = requiredFunctions{i};
        resolved = which(f);
        if isempty(resolved) && ~(exist(f, 'builtin') == 5)
            missingFunctions{end+1} = f;
            resolved = '';
        elseif isempty(resolved) && exist(f, 'builtin') == 5
            resolved = '<MATLAB builtin>';
        end
        functionPaths.(matlab.lang.makeValidName(f)) = resolved;
    end

    optionalFunctions = {'eeglab', 'eeg_getversion', 'eegplugin_microstatelab'};
    for i = 1:numel(optionalFunctions)
        f = optionalFunctions{i};
        resolved = which(f);
        if isempty(resolved)
            resolved = '';
        end
        functionPaths.(matlab.lang.makeValidName(f)) = resolved;
    end
end

function runtimeInfo = collect_runtime_info(functionPaths, scriptIdentity)
    if nargin < 2 || isempty(scriptIdentity) || ~isstruct(scriptIdentity)
        scriptIdentity = struct();
        scriptIdentity.expected_filename = 'archive_microstate_completed_sets.m';
        scriptIdentity.actual_mfilename = '';
        scriptIdentity.actual_filename = '';
        scriptIdentity.actual_fullpath = '';
        scriptIdentity.actual_fullpath_mfilename = '';
        scriptIdentity.name_matches_expected = false;
        scriptIdentity.name_mismatch_note = 'Script identity was not captured at top-level execution.';
        scriptIdentity.identity_capture_method = 'collect_runtime_info_fallback';
    elseif ~isfield(scriptIdentity, 'identity_capture_method')
        scriptIdentity.identity_capture_method = '';
    end

    runtimeInfo = struct();
    runtimeInfo.saved_script = scriptIdentity.expected_filename;
    runtimeInfo.saved_script_expected_filename = scriptIdentity.expected_filename;
    runtimeInfo.saved_script_actual_mfilename = scriptIdentity.actual_mfilename;
    runtimeInfo.saved_script_actual_filename = scriptIdentity.actual_filename;
    runtimeInfo.script_fullpath = scriptIdentity.actual_fullpath;
    if isfield(scriptIdentity, 'actual_fullpath_mfilename')
        runtimeInfo.script_fullpath_mfilename = scriptIdentity.actual_fullpath_mfilename;
    else
        runtimeInfo.script_fullpath_mfilename = '';
    end
    runtimeInfo.saved_script_name_matches_expected = scriptIdentity.name_matches_expected;
    runtimeInfo.saved_script_name_mismatch_note = scriptIdentity.name_mismatch_note;
    runtimeInfo.script_identity_capture_method = scriptIdentity.identity_capture_method;
    runtimeInfo.matlab_version = version;
    runtimeInfo.matlab_release = version('-release');
    runtimeInfo.computer = computer;
    runtimeInfo.matlabroot = matlabroot;
    runtimeInfo.function_paths = functionPaths;
    runtimeInfo.eeglab_version = '';
    runtimeInfo.microstatelab_plugin_path = '';

    try
        if exist('eeg_getversion', 'file') == 2
            runtimeInfo.eeglab_version = eeg_getversion;
        end
    catch ME
        runtimeInfo.eeglab_version = ['unavailable: ' ME.message];
    end

    try
        p = which('eegplugin_microstatelab');
        if ~isempty(p)
            runtimeInfo.microstatelab_plugin_path = p;
        end
    catch ME
        runtimeInfo.microstatelab_plugin_path = ['unavailable: ' ME.message];
    end
end

function print_struct_paths(S)
    f = fieldnames(S);
    for i = 1:numel(f)
        value = S.(f{i});
        if isempty(value)
            value = '<not resolved>';
        end
        fprintf('  %-28s : %s\n', f{i}, value);
    end
end

function [ALLEEG, EEG, CURRENTSET] = try_store_current_eeg_to_alleeg(ALLEEG, EEG, CURRENTSET, cfg)
    if isempty(EEG) || isempty(CURRENTSET) || ~isstruct(EEG) || ~isnumeric(CURRENTSET)
        return;
    end

    if numel(EEG) ~= numel(CURRENTSET)
        if any(arrayfun(@(x) microstate_set_has_stats(x, cfg), EEG))
            warning('MicrostateArchive:AutoStoreShapeMismatch', ...
                ['Current EEG contains msinfo.MSStats, but numel(EEG)=%d and numel(CURRENTSET)=%d. ', ...
                 'Automatic eeg_store was skipped to avoid unintended ALLEEG modification.'], ...
                numel(EEG), numel(CURRENTSET));
        end
        return;
    end

    hasStats = false(1, numel(EEG));
    for k = 1:numel(EEG)
        hasStats(k) = microstate_set_has_stats(EEG(k), cfg);
    end

    if any(hasStats)
        [ALLEEG, EEG, CURRENTSET] = eeg_store(ALLEEG, EEG, CURRENTSET);
        fprintf('Current EEG with valid msinfo.MSStats was stored into ALLEEG before saving.\n');
    end
end

function tf = microstate_set_has_stats(EEG, cfg)
    info = classify_microstate_set(EEG, cfg);
    tf = info.hasMSStats && ~isempty(info.statsClasses);
end

function info = classify_microstate_set(EEG, cfg)
    info = struct();
    info.hasMSInfo = false;
    info.hasMSMaps = false;
    info.hasMSStats = false;
    info.hasChildren = false;
    info.isDynamicsSet = false;
    info.mapClasses = [];
    info.statsClasses = [];
    info.mapValidationMessage = '';
    info.statsValidationMessage = '';
    info.dynamicsEvidence = strings(0, 1);

    if ~isstruct(EEG) || ~isfield(EEG, 'msinfo') || isempty(EEG.msinfo) || ~isstruct(EEG.msinfo)
        return;
    end

    info.hasMSInfo = true;
    ms = EEG.msinfo;

    if isfield(ms, 'MSMaps') && isstruct(ms.MSMaps) && ~isempty(ms.MSMaps)
        [info.mapClasses, info.mapValidationMessage] = find_valid_msmap_entries(ms.MSMaps, EEG, cfg);
        info.hasMSMaps = ~isempty(info.mapClasses);
    else
        info.mapValidationMessage = 'MSMaps missing, empty, or not a struct array.';
    end

    if isfield(ms, 'MSStats') && isstruct(ms.MSStats) && ~isempty(ms.MSStats)
        [info.statsClasses, info.statsValidationMessage] = find_nonempty_struct_entries( ...
            ms.MSStats, cfg.minimumNonemptyMSStatsFields, cfg.requiredMSStatsFieldsForCompleted);
        info.hasMSStats = ~isempty(info.statsClasses);
    else
        info.statsValidationMessage = 'MSStats missing, empty, or not a struct array.';
    end

    info.hasChildren = isfield(ms, 'children') && ~isempty(ms.children);

    [info.isDynamicsSet, info.dynamicsEvidence] = detect_microstate_dynamics_set(EEG, ms, info, cfg);
end

function [ok, msg] = compare_microstate_payload_for_category(beforeInfo, afterInfo, category)
    ok = false;
    category = char(string(category));
    problems = strings(0, 1);

    if ~isstruct(beforeInfo) || ~isstruct(afterInfo)
        msg = 'Invalid microstate classification information supplied for payload comparison.';
        return;
    end

    if beforeInfo.hasMSInfo && ~afterInfo.hasMSInfo
        problems(end+1, 1) = 'msinfo was present before the operation but missing or unusable afterward.';
    end

    if beforeInfo.hasMSMaps
        if ~afterInfo.hasMSMaps
            problems(end+1, 1) = 'validated MSMaps were present before the operation but missing or invalid afterward.';
        elseif ~isempty(beforeInfo.mapClasses) && ~all(ismember(beforeInfo.mapClasses, afterInfo.mapClasses))
            problems(end+1, 1) = sprintf('MSMaps class entries changed: before=%s, after=%s.', ...
                char(join_numbers(beforeInfo.mapClasses)), char(join_numbers(afterInfo.mapClasses)));
        end
    end

    switch category
        case 'individual_backfit_completed'
            if ~beforeInfo.hasMSStats
                problems(end+1, 1) = 'internal error: individual_backfit_completed was selected without valid MSStats before the operation.';
            elseif ~afterInfo.hasMSStats
                problems(end+1, 1) = 'valid MSStats required for individual_backfit_completed is missing or invalid afterward.';
            elseif ~isempty(beforeInfo.statsClasses) && ~all(ismember(beforeInfo.statsClasses, afterInfo.statsClasses))
                problems(end+1, 1) = sprintf('MSStats class entries changed: before=%s, after=%s.', ...
                    char(join_numbers(beforeInfo.statsClasses)), char(join_numbers(afterInfo.statsClasses)));
            end
            if ~beforeInfo.isDynamicsSet && afterInfo.isDynamicsSet
                problems(end+1, 1) = 'individual_backfit_completed became dynamics-like after the operation.';
            end

        case 'template_map_set'
            if ~beforeInfo.hasMSMaps
                problems(end+1, 1) = 'internal error: template_map_set was selected without usable MSMaps before the operation.';
            elseif ~afterInfo.hasMSMaps
                problems(end+1, 1) = 'usable MSMaps required for template_map_set is missing or invalid afterward.';
            end
            if ~beforeInfo.hasChildren
                problems(end+1, 1) = 'internal error: template_map_set was selected without msinfo.children before the operation.';
            elseif ~afterInfo.hasChildren
                problems(end+1, 1) = 'msinfo.children required for template_map_set is missing afterward.';
            end
            if afterInfo.hasMSStats || afterInfo.isDynamicsSet
                problems(end+1, 1) = 'template_map_set changed to a non-template microstate category after the operation.';
            end

        case 'individual_maps_only'
            if ~beforeInfo.hasMSMaps
                problems(end+1, 1) = 'internal error: individual_maps_only was selected without usable MSMaps before the operation.';
            elseif ~afterInfo.hasMSMaps
                problems(end+1, 1) = 'usable MSMaps required for individual_maps_only is missing or invalid afterward.';
            end
            if afterInfo.hasMSStats || afterInfo.hasChildren || afterInfo.isDynamicsSet
                problems(end+1, 1) = 'individual_maps_only changed to completed/template/dynamics category after the operation.';
            end

        case 'dynamics_set'
            if ~beforeInfo.isDynamicsSet
                problems(end+1, 1) = 'internal error: dynamics_set was selected without dynamics classification before the operation.';
            elseif ~afterInfo.isDynamicsSet
                problems(end+1, 1) = 'dynamics-set classification was lost afterward.';
            end
            if beforeInfo.hasMSStats
                if ~afterInfo.hasMSStats
                    problems(end+1, 1) = 'valid MSStats present in the dynamics set before the operation is missing or invalid afterward.';
                elseif ~isempty(beforeInfo.statsClasses) && ~all(ismember(beforeInfo.statsClasses, afterInfo.statsClasses))
                    problems(end+1, 1) = sprintf('Dynamics-set MSStats class entries changed: before=%s, after=%s.', ...
                        char(join_numbers(beforeInfo.statsClasses)), char(join_numbers(afterInfo.statsClasses)));
                end
            end

        otherwise
            problems(end+1, 1) = sprintf('Unsupported saved category for MICROSTATELAB payload validation: %s.', category);
    end

    if isempty(problems)
        ok = true;
        msg = 'PASS';
    else
        msg = char(strjoin(problems, ' '));
    end
end

function [classes, validationMessage] = find_valid_msmap_entries(MSMaps, EEG, cfg)
    classes = [];
    messages = strings(0, 1);

    if isempty(MSMaps) || ~isstruct(MSMaps)
        validationMessage = 'MSMaps missing, empty, or not a struct array.';
        return;
    end

    requireChannelMatch = true;
    if isfield(cfg, 'requireMSMapsChannelDimensionMatch')
        requireChannelMatch = logical(cfg.requireMSMapsChannelDimensionMatch);
    end

    requireFiniteValues = true;
    if isfield(cfg, 'requireFiniteMSMapsValues')
        requireFiniteValues = logical(cfg.requireFiniteMSMapsValues);
    end

    rejectAllZeroMaps = true;
    if isfield(cfg, 'rejectAllZeroMSMaps')
        rejectAllZeroMaps = logical(cfg.rejectAllZeroMSMaps);
    end

    nbchan = get_numeric_scalar_field(EEG, 'nbchan');
    hasUsableNbchan = isfinite(nbchan) && nbchan > 0;

    for k = 1:numel(MSMaps)
        try
            if ~isfield(MSMaps(k), 'Maps')
                messages(end+1, 1) = sprintf('Entry %d skipped: required Maps field is missing.', k);
                continue;
            end

            maps = MSMaps(k).Maps;
            if isempty(maps)
                messages(end+1, 1) = sprintf('Entry %d skipped: Maps field is empty.', k);
                continue;
            end

            if ~(isnumeric(maps) || islogical(maps))
                messages(end+1, 1) = sprintf('Entry %d skipped: Maps field is %s, expected numeric/logical.', ...
                    k, class(maps));
                continue;
            end

            if ~isreal(maps)
                messages(end+1, 1) = sprintf('Entry %d skipped: Maps field is complex-valued.', k);
                continue;
            end

            if ~ismatrix(maps) || size(maps, 1) < 1 || size(maps, 2) < 1
                messages(end+1, 1) = sprintf('Entry %d skipped: Maps field has invalid dimensions %s.', ...
                    k, mat2str(size(maps)));
                continue;
            end

            mapValues = double(maps(:));
            finiteMask = isfinite(mapValues);
            if requireFiniteValues && any(~finiteMask)
                messages(end+1, 1) = sprintf('Entry %d skipped: Maps field contains NaN or Inf values.', k);
                continue;
            elseif ~requireFiniteValues && ~any(finiteMask)
                messages(end+1, 1) = sprintf('Entry %d skipped: Maps field contains no finite numeric values.', k);
                continue;
            end

            if rejectAllZeroMaps && any(finiteMask)
                finiteMaps = mapValues(finiteMask);
                if all(abs(finiteMaps) <= eps(max(1, max(abs(finiteMaps)))))
                    messages(end+1, 1) = sprintf('Entry %d skipped: Maps field is numerically all zero.', k);
                    continue;
                end
            end

            mapSize = size(maps);
            if requireChannelMatch && hasUsableNbchan && ~any(mapSize(1:2) == nbchan)
                messages(end+1, 1) = sprintf(['Entry %d skipped: Maps dimensions %s do not contain an axis ', ...
                    'matching EEG.nbchan=%g.'], k, mat2str(mapSize), nbchan);
                continue;
            end

            if isfield(MSMaps(k), 'Labels') && ~isempty(MSMaps(k).Labels)
                try
                    labels = string(MSMaps(k).Labels);
                    labels = labels(:);
                    labels = labels(strlength(strtrim(labels)) > 0);
                    inferredMapCount = infer_msmap_count(mapSize, nbchan);
                    if ~isempty(labels) && isfinite(inferredMapCount) && numel(labels) ~= inferredMapCount
                        messages(end+1, 1) = sprintf(['Entry %d usable with Maps matrix, but label count ', ...
                            '(%d) does not match inferred map count (%g).'], ...
                            k, numel(labels), inferredMapCount);
                    end
                catch MElabel
                    messages(end+1, 1) = sprintf('Entry %d usable with Maps matrix, but Labels sanity check failed: %s.', ...
                        k, MElabel.message);
                end
            end

            classes(end+1) = k;
        catch ME
            messages(end+1, 1) = sprintf('Entry %d skipped after MSMaps validation error: %s.', k, ME.message);
        end
    end

    if isempty(messages)
        validationMessage = 'PASS';
    elseif isempty(classes)
        validationMessage = char(strjoin(messages, ' '));
    else
        validationMessage = char("PASS_WITH_NOTES: " + strjoin(messages, ' '));
    end
end

function nMaps = infer_msmap_count(mapSize, nbchan)
    nMaps = NaN;
    if isempty(mapSize) || numel(mapSize) < 2
        return;
    end

    if isfinite(nbchan) && nbchan > 0
        if mapSize(2) == nbchan
            nMaps = mapSize(1);
        elseif mapSize(1) == nbchan
            nMaps = mapSize(2);
        end
    else
        nMaps = mapSize(1);
    end
end

function [classes, validationMessage] = find_nonempty_struct_entries(S, minimumNonemptyFields, requiredFields)
    classes = [];
    messages = strings(0, 1);

    if nargin < 2 || isempty(minimumNonemptyFields)
        minimumNonemptyFields = 1;
    end
    if nargin < 3 || isempty(requiredFields)
        requiredFields = {};
    end

    if isempty(S) || ~isstruct(S)
        validationMessage = 'Input is empty or not a struct array.';
        return;
    end

    requiredFields = cellstr(string(requiredFields));

    for k = 1:numel(S)
        try
            f = fieldnames(S(k));
            nonemptyCount = 0;
            for i = 1:numel(f)
                if ~isempty(S(k).(f{i}))
                    nonemptyCount = nonemptyCount + 1;
                end
            end

            hasRequired = true;
            missingRequired = strings(0, 1);
            for r = 1:numel(requiredFields)
                rf = requiredFields{r};
                if ~isfield(S(k), rf) || isempty(S(k).(rf))
                    hasRequired = false;
                    missingRequired(end+1, 1) = string(rf);
                end
            end

            if nonemptyCount >= minimumNonemptyFields && hasRequired
                classes(end+1) = k;
            else
                if ~hasRequired
                    messages(end+1, 1) = sprintf('Entry %d skipped: missing required field(s): %s.', ...
                        k, strjoin(missingRequired, ', '));
                else
                    messages(end+1, 1) = sprintf('Entry %d skipped: only %d nonempty field(s), required %d.', ...
                        k, nonemptyCount, minimumNonemptyFields);
                end
            end
        catch ME
            messages(end+1, 1) = sprintf('Entry %d skipped after validation error: %s.', k, ME.message);
        end
    end

    if isempty(messages)
        validationMessage = 'PASS';
    else
        validationMessage = char(strjoin(messages, ' '));
    end
end

function [isDynamicsSet, evidence] = detect_microstate_dynamics_set(EEG, ms, info, cfg)
    evidence = strings(0, 1);
    isDynamicsSet = false;

    setName = lower(string(get_eeg_text_field(EEG, 'setname')));
    fileName = lower(string(get_eeg_text_field(EEG, 'filename')));
    nameText = setName + " " + fileName;

    nameLooksDynamics = false;
    patterns = string(cfg.dynamicsNamePatterns);
    for i = 1:numel(patterns)
        if strlength(patterns(i)) > 0 && contains(nameText, lower(patterns(i)))
            nameLooksDynamics = true;
            evidence(end+1, 1) = "name_pattern:" + patterns(i);
        end
    end

    fitParRectNorm = false;
    fitParFieldNames = strings(0, 1);
    if isfield(ms, 'FitPar') && isstruct(ms.FitPar) && ~isempty(ms.FitPar)
        if isfield(ms.FitPar, 'Rectify')
            fitParRectNorm = true;
            fitParFieldNames(end+1, 1) = "Rectify";
        end
        if isfield(ms.FitPar, 'Normalize')
            fitParRectNorm = true;
            fitParFieldNames(end+1, 1) = "Normalize";
        end
        if fitParRectNorm
            evidence(end+1, 1) = "FitPar." + strjoin(unique(fitParFieldNames), "_or_");
        end
    end

    nbchan = get_numeric_scalar_field(EEG, 'nbchan');
    maxDynamicsChannels = cfg.maxDynamicsChannelsForHeuristic;
    if isempty(maxDynamicsChannels) || ~isfinite(maxDynamicsChannels) || maxDynamicsChannels < 1
        maxDynamicsChannels = 12;
    end
    lowChannelCount = isfinite(nbchan) && nbchan > 0 && nbchan <= maxDynamicsChannels;
    if lowChannelCount
        evidence(end+1, 1) = "low_channel_count(nbchan=" + string(nbchan) + ")";
    end

    classLikeLabels = false;
    if lowChannelCount
        classLikeLabels = has_microstate_class_like_channel_labels(EEG, nbchan, cfg);
        if classLikeLabels
            evidence(end+1, 1) = "microstate_class_like_channel_labels";
        end
    end

    protectValidMSStats = ~isfield(cfg, 'protectValidMSStatsFromDynamicsDetection') || ...
        logical(cfg.protectValidMSStatsFromDynamicsDetection);
    allowNameOnly = isfield(cfg, 'allowNameOnlyDynamicsDetection') && ...
        logical(cfg.allowNameOnlyDynamicsDetection);
    allowFitParOnly = isfield(cfg, 'allowFitParOnlyDynamicsDetection') && ...
        logical(cfg.allowFitParOnlyDynamicsDetection);

    if fitParRectNorm && lowChannelCount
        isDynamicsSet = true;
        evidence(end+1, 1) = "dynamics_decision:FitPar_plus_low_channel_count";
        if protectValidMSStats && info.hasMSStats
            evidence(end+1, 1) = "valid_MSStats_present_but_overridden_by_strong_dynamics_evidence";
        end
        return;
    end

    if nameLooksDynamics && lowChannelCount
        if ~info.hasMSStats || ~protectValidMSStats || classLikeLabels
            isDynamicsSet = true;
            if classLikeLabels
                evidence(end+1, 1) = "dynamics_decision:name_pattern_plus_low_channel_count_plus_class_labels";
            else
                evidence(end+1, 1) = "dynamics_decision:name_pattern_plus_low_channel_count";
            end
            if protectValidMSStats && info.hasMSStats
                evidence(end+1, 1) = "valid_MSStats_present_but_overridden_by_strong_dynamics_evidence";
            end
            return;
        else
            evidence(end+1, 1) = "name_pattern_plus_low_channel_count_suppressed_because_valid_MSStats_present";
        end
    end

    if nameLooksDynamics && allowNameOnly
        if protectValidMSStats && info.hasMSStats
            evidence(end+1, 1) = "name_only_detection_suppressed_because_valid_MSStats_present";
        else
            isDynamicsSet = true;
            evidence(end+1, 1) = "dynamics_decision:name_only_detection_enabled";
            return;
        end
    elseif nameLooksDynamics
        evidence(end+1, 1) = "name_pattern_not_decisive_without_low_channel_count";
    end

    if fitParRectNorm && allowFitParOnly
        if protectValidMSStats && info.hasMSStats
            evidence(end+1, 1) = "FitPar_only_detection_suppressed_because_valid_MSStats_present";
        else
            isDynamicsSet = true;
            evidence(end+1, 1) = "dynamics_decision:FitPar_only_detection_enabled";
            return;
        end
    elseif fitParRectNorm
        evidence(end+1, 1) = "FitPar_not_decisive_without_low_channel_count";
    elseif lowChannelCount
        evidence(end+1, 1) = "low_channel_count_not_decisive_without_name_or_FitPar_evidence";
    end

    if protectValidMSStats && info.hasMSStats && (nameLooksDynamics || fitParRectNorm || lowChannelCount || classLikeLabels)
        evidence(end+1, 1) = "weak_dynamics_evidence_suppressed_because_valid_MSStats_present";
    end
end

function [doSave, category, outDir, reason] = decide_microstate_set_save(info, cfg, dirs)
    doSave = false;
    category = 'not_saved';
    outDir = dirs.base;
    reason = '';

    if ~info.hasMSInfo
        reason = 'No usable MICROSTATELAB msinfo struct field.';
        return;
    end

    if info.isDynamicsSet
        if cfg.saveDynamicsSets
            doSave = true;
            category = 'dynamics_set';
            outDir = dirs.dynamics;
        else
            reason = 'Microstate dynamics time-series dataset skipped by cfg.saveDynamicsSets=false.';
            category = 'dynamics_set_skipped';
        end
        return;
    end

    if info.hasMSStats
        if cfg.saveBackfitCompletedIndividualSets
            doSave = true;
            category = 'individual_backfit_completed';
            outDir = dirs.individual;
        else
            reason = 'Backfit-completed individual dataset skipped by cfg.saveBackfitCompletedIndividualSets=false.';
            category = 'individual_backfit_completed_skipped';
        end
        return;
    end

    if info.hasMSMaps && info.hasChildren
        if cfg.saveTemplateMapSets
            doSave = true;
            category = 'template_map_set';
            outDir = dirs.templates;
        else
            reason = 'Template map dataset skipped by cfg.saveTemplateMapSets=false.';
            category = 'template_map_set_skipped';
        end
        return;
    end

    if info.hasMSMaps && ~info.hasMSStats && ~info.hasChildren
        if cfg.saveMapOnlyIndividualSets
            doSave = true;
            category = 'individual_maps_only';
            outDir = dirs.mapsOnly;
        else
            reason = ['Individual dataset has microstate maps but no valid msinfo.MSStats. ', ...
                      'It was skipped because cfg.saveMapOnlyIndividualSets=false.'];
            category = 'individual_maps_only_skipped';
        end
        return;
    end

    reason = 'msinfo exists, but neither usable MSMaps nor valid MSStats were found.';
end

function [outputName, usedOutputPaths] = build_output_filename(EEG, iSet, outDir, cfg, usedOutputPaths)
    originalFilename = get_eeg_text_field(EEG, 'filename');
    setName = get_eeg_text_field(EEG, 'setname');

    if strlength(originalFilename) > 0
        [~, base, ~] = fileparts(char(originalFilename));
    elseif strlength(setName) > 0
        base = char(setName);
    else
        base = sprintf('ALLEEG_%03d', iSet);
    end

    base = sanitize_filename_base(base, cfg.maxFilenameBaseLength);

    if cfg.appendOutputSuffix
        suffix = char(string(cfg.outputSuffix));
        if ~isempty(suffix) && ~endsWith(string(base), string(suffix), 'IgnoreCase', true)
            base = [base suffix];
        end
    end

    candidate = [base '.set'];
    candidatePath = canonical_output_path(fullfile(outDir, candidate));
    counter = 1;

    while any(usedOutputPaths == candidatePath) || ...
            output_pair_exists(fullfile(outDir, candidate))
        candidate = sprintf('%s_%03d.set', base, counter);
        candidatePath = canonical_output_path(fullfile(outDir, candidate));
        counter = counter + 1;
    end

    usedOutputPaths(end+1, 1) = candidatePath;
    outputName = candidate;
end

function base = sanitize_filename_base(base, maxBaseLength)
    base = char(string(base));
    base = strtrim(base);
    base = regexprep(base, '[<>:"/\\|?*\x00-\x1F]', '_');
    base = regexprep(base, '\s+', '_');
    base = regexprep(base, '_+', '_');
    base = regexprep(base, '^\.+', '');
    base = regexprep(base, '[\. ]+$', '');

    if isempty(base)
        base = 'unnamed_set';
    end

    reserved = {'CON','PRN','AUX','NUL', ...
                'COM1','COM2','COM3','COM4','COM5','COM6','COM7','COM8','COM9', ...
                'LPT1','LPT2','LPT3','LPT4','LPT5','LPT6','LPT7','LPT8','LPT9'};
    if any(strcmpi(base, reserved))
        base = ['set_' base];
    end

    if nargin >= 2 && ~isempty(maxBaseLength) && isfinite(maxBaseLength) && maxBaseLength > 0
        if strlength(string(base)) > maxBaseLength
            base = char(extractBefore(string(base), maxBaseLength + 1));
            base = regexprep(base, '[\. ]+$', '');
            if isempty(base)
                base = 'unnamed_set';
            end
        end
    end
end

function p = canonical_output_path(p)
    pChar = char(string(p));
    if isempty(pChar)
        p = "";
        return;
    end

    try
        pChar = char(java.io.File(pChar).getCanonicalPath());
    catch
        try
            pChar = char(java.io.File(pChar).getAbsolutePath());
        catch
            try
                [parentDir, baseName, extName] = fileparts(pChar);
                if isempty(parentDir)
                    parentDir = pwd;
                elseif exist(parentDir, 'dir') == 7
                    oldDir = pwd;
                    cleaner = onCleanup(@() cd(oldDir));
                    cd(parentDir);
                    parentDir = pwd;
                end
                pChar = fullfile(parentDir, [baseName extName]);
            catch
                pChar = char(string(pChar));
            end
        end
    end

    if numel(pChar) > 1
        pChar = regexprep(pChar, '[\\/]+$', '');
    end
    if ispc
        pChar = lower(pChar);
    end
    p = string(pChar);
end

function assert_output_is_not_source_file(EEG, outputPath)
    srcFilename = char(get_eeg_text_field(EEG, 'filename'));
    srcFilepath = char(get_eeg_text_field(EEG, 'filepath'));
    if isempty(srcFilename) || isempty(srcFilepath)
        return;
    end

    sourcePath = fullfile(srcFilepath, srcFilename);
    if canonical_output_path(sourcePath) == canonical_output_path(outputPath)
        error(['Output path is identical to the source EEG .set file: %s. ', ...
               'Use a separate output folder and suffix.'], outputPath);
    end
end

function EEG = append_microstate_completed_save_metadata(EEG, cfg, info, category, outputName, outDir, iSet, runtimeInfo)
    if ~isfield(EEG, 'etc') || isempty(EEG.etc)
        EEG.etc = struct();
    elseif ~isstruct(EEG.etc)
        oldEtc = EEG.etc;
        EEG.etc = struct();
        EEG.etc.nonstruct_etc_original_before_microstate_completed_save = oldEtc;
    end

    if isfield(EEG.etc, 'microstate_completed_save')
        previousMeta = EEG.etc.microstate_completed_save;
        if isfield(EEG.etc, 'microstate_completed_save_previous') && iscell(EEG.etc.microstate_completed_save_previous)
            EEG.etc.microstate_completed_save_previous{end+1} = previousMeta;
        else
            EEG.etc.microstate_completed_save_previous = {previousMeta};
        end
    end

    meta = struct();
    meta.saved_on = char(datetime('now', 'TimeZone', 'local', 'Format', 'yyyy-MM-dd HH:mm:ss Z'));
    meta.saved_by = 'archive_microstate_completed_sets.m';
    meta.executed_script_file = runtimeInfo.saved_script_actual_filename;
    meta.script_fullpath = runtimeInfo.script_fullpath;
    meta.script_fullpath_mfilename = runtimeInfo.script_fullpath_mfilename;
    meta.script_identity_capture_method = runtimeInfo.script_identity_capture_method;
    meta.script_name_matches_expected = runtimeInfo.saved_script_name_matches_expected;
    meta.script_name_mismatch_note = runtimeInfo.saved_script_name_mismatch_note;
    meta.alleeg_index = iSet;
    meta.source_setname = char(get_eeg_text_field(EEG, 'setname'));
    meta.source_filename = char(get_eeg_text_field(EEG, 'filename'));
    meta.source_filepath = char(get_eeg_text_field(EEG, 'filepath'));
    meta.category = category;
    meta.output_file = outputName;
    meta.output_directory = outDir;
    meta.has_msinfo = info.hasMSInfo;
    meta.has_ms_maps = info.hasMSMaps;
    meta.has_ms_stats = info.hasMSStats;
    meta.has_children = info.hasChildren;
    meta.is_dynamics_set = info.isDynamicsSet;
    meta.map_classes = info.mapClasses;
    meta.stats_classes = info.statsClasses;
    meta.map_validation_message = info.mapValidationMessage;
    meta.stats_validation_message = info.statsValidationMessage;
    meta.dynamics_evidence = cellstr(info.dynamicsEvidence);
    meta.msinfo_preservation_note = ['This file was saved after MICROSTATELAB processing from the current ALLEEG workspace. ', ...
                                     'The original MICROSTATELAB EEG.msinfo structure was preserved in the saved EEG structure.'];
    meta.save_parameters = make_metadata_safe(cfg);
    meta.runtime_info = make_metadata_safe(runtimeInfo);

    EEG.etc.microstate_completed_save = meta;
end

function out = make_metadata_safe(in)
    if isstring(in)
        if isscalar(in)
            out = char(in);
        else
            out = cellstr(in);
        end
    elseif isa(in, 'datetime')
        out = char(in);
    elseif isstruct(in)
        out = in;
        for k = 1:numel(in)
            f = fieldnames(in(k));
            for i = 1:numel(f)
                out(k).(f{i}) = make_metadata_safe(in(k).(f{i}));
            end
        end
    elseif iscell(in)
        out = cell(size(in));
        for i = 1:numel(in)
            out{i} = make_metadata_safe(in{i});
        end
    else
        out = in;
    end
end

function EEG = force_load_numeric_data_if_possible(EEG, sourceName, sourceDir)
    if ~isfield(EEG, 'data') || isempty(EEG.data) || isnumeric(EEG.data) || islogical(EEG.data)
        return;
    end

    if ~(ischar(EEG.data) || isstring(EEG.data))
        error('Temporary loaded EEG.data has unsupported class: %s', class(EEG.data));
    end

    try
        EEG = eeg_checkset(EEG, 'loaddata');
    catch
    end

    if isfield(EEG, 'data') && (isnumeric(EEG.data) || islogical(EEG.data))
        return;
    end

    EEGreloaded = pop_loadset('filename', sourceName, 'filepath', sourceDir);
    try
        EEGreloaded = eeg_checkset(EEGreloaded, 'loaddata');
    catch
    end

    if ~isfield(EEGreloaded, 'data') || ~(isnumeric(EEGreloaded.data) || islogical(EEGreloaded.data))
        error('Could not force-load numeric data from verified temporary .set: %s', fullfile(sourceDir, sourceName));
    end

    EEG.data = EEGreloaded.data;
    if isfield(EEGreloaded, 'icaact')
        EEG.icaact = EEGreloaded.icaact;
    end
end

function EEG = reset_output_datfile_reference(EEG, outputName, cfg)
    if ~isfield(EEG, 'datfile')
        return;
    end

    if strcmpi(strtrim(cfg.saveMode), 'twofiles')
        [~, outputBase, ~] = fileparts(outputName);
        EEG.datfile = [outputBase '.fdt'];
    else
        EEG.datfile = '';
    end
end

% Writes to a temporary .set/.fdt pair, verifies reloaded EEG.msinfo integrity, and verifies the final save.
function saveResult = save_set_safely(EEGsave, outputName, outDir, cfg, expectedInfo, expectedIntegrity, category)
    outputPath = fullfile(outDir, outputName);
    tmpName = make_temporary_set_name(outDir);
    tmpPath = fullfile(outDir, tmpName);

    saveResult = initialize_save_result();
    saveResult.tempOutputPath = string(tmpPath);
    saveResult.saveStrategy = 'verified_staged_save_to_new_files';
    saveResult.saveModeRequested = string(cfg.saveMode);

    if output_pair_exists(tmpPath) || output_pair_exists(outputPath)
        error('Refusing to overwrite an archive or staging file.');
    end
    safeToDeleteFinalPartial = false;

    try
        [~, tmpSaveInfo] = save_set_with_fallback(EEGsave, tmpName, outDir, cfg);
        saveResult.saveModeUsed = tmpSaveInfo.modeUsed;
        saveResult.saveModeFallbackUsed = tmpSaveInfo.fallbackUsed;

        if exist(tmpPath, 'file') ~= 2
            error('Temporary pop_saveset finished, but temporary .set file was not found: %s', tmpPath);
        end

        if cfg.reloadCheck
            [tmpOK, tmpMsg] = reload_check_microstate_file( ...
                tmpName, outDir, expectedInfo, expectedIntegrity, category, cfg, outputName, outDir);
            if ~tmpOK
                error('Temporary saved-file reload check failed before final save: %s', tmpMsg);
            end
        end

        EEGtmp = pop_loadset('filename', tmpName, 'filepath', outDir);
        EEGtmp = force_load_numeric_data_if_possible(EEGtmp, tmpName, outDir);
        if ~isfield(cfg, 'validateMicrostatePayloadBeforeFinalSave') || cfg.validateMicrostatePayloadBeforeFinalSave
            tmpLoadedInfo = classify_microstate_set(EEGtmp, cfg);
            [tmpPayloadOK, tmpPayloadMsg] = compare_microstate_payload_for_category( ...
                expectedInfo, tmpLoadedInfo, category);
            if ~tmpPayloadOK
                error('Verified temporary file lost category-critical MICROSTATELAB payload before final save: %s', tmpPayloadMsg);
            end
        end
        EEGtmp.filename = outputName;
        EEGtmp.filepath = outDir;
        EEGtmp = reset_output_datfile_reference(EEGtmp, outputName, cfg);

        if output_pair_exists(outputPath)
            error('A file appeared at the output path while staging the archive.');
        end
        safeToDeleteFinalPartial = true;

        [~, finalSaveInfo] = save_set_with_fallback(EEGtmp, outputName, outDir, cfg);
        saveResult.saveModeUsed = finalSaveInfo.modeUsed;
        saveResult.saveModeFallbackUsed = saveResult.saveModeFallbackUsed || finalSaveInfo.fallbackUsed;

        if exist(outputPath, 'file') ~= 2
            error('Final pop_saveset finished, but the output .set file was not found: %s', outputPath);
        end

        if cfg.reloadCheck
            [reloadOK, reloadMsg, reloadDetails] = reload_check_microstate_file( ...
                outputName, outDir, expectedInfo, expectedIntegrity, category, cfg, outputName, outDir);
            saveResult.reloadOK = reloadOK;
            saveResult.reloadMessage = string(reloadMsg);
            saveResult.metadataCheckMessage = string(reloadDetails.metadataCheckMessage);
            saveResult.basicIdentityCheckMessage = string(reloadDetails.basicIdentityCheckMessage);
            saveResult.dataSummaryCheckMessage = string(reloadDetails.dataSummaryCheckMessage);
            saveResult.msinfoCheckMessage = string(reloadDetails.msinfoCheckMessage);
            if ~reloadOK
                error('Final saved-file reload check failed: %s', reloadMsg);
            end
        else
            saveResult.reloadOK = false;
            saveResult.reloadMessage = "not_checked";
            saveResult.metadataCheckMessage = "not_checked";
            saveResult.basicIdentityCheckMessage = "not_checked";
            saveResult.dataSummaryCheckMessage = "not_checked";
            saveResult.msinfoCheckMessage = "not_checked";
        end

        remove_output_pair_if_exists(tmpPath, outDir);

    catch ME
        remove_output_pair_if_exists(tmpPath, outDir);

        if safeToDeleteFinalPartial
            remove_output_pair_if_exists(outputPath, outDir);
        end

        rethrow(ME);
    end
end

function result = initialize_save_result()
    result = struct();
    result.tempOutputPath = "";
    result.saveStrategy = "";
    result.saveModeRequested = "";
    result.saveModeUsed = "";
    result.saveModeFallbackUsed = false;
    result.reloadOK = false;
    result.reloadMessage = "";
    result.metadataCheckMessage = "";
    result.basicIdentityCheckMessage = "";
    result.dataSummaryCheckMessage = "";
    result.msinfoCheckMessage = "";
end

function tmpName = make_temporary_set_name(outDir)
    [~, tmpBase] = fileparts(tempname(outDir));
    tmpName = [tmpBase '.set'];
end

function [EEGout, saveInfo] = save_set_with_fallback(EEG, outputName, outDir, cfg)
    saveInfo = struct();
    saveInfo.modeRequested = string(cfg.saveMode);
    saveInfo.modeUsed = "default";
    saveInfo.fallbackUsed = false;
    saveInfo.message = "";

    if isfield(cfg, 'saveMode') && strlength(string(cfg.saveMode)) > 0
        try
            EEGout = pop_saveset(EEG, ...
                'filename', outputName, ...
                'filepath', outDir, ...
                'savemode', char(string(cfg.saveMode)));
            saveInfo.modeUsed = string(cfg.saveMode);
            return;
        catch ME
            if cfg.allowSaveModeFallback && is_savemode_related_error(ME)
                warning('MicrostateArchive:SaveModeFallback', ...
                    'pop_saveset did not accept savemode=%s. Retrying without savemode. Original error: %s', ...
                    char(string(cfg.saveMode)), ME.message);
                saveInfo.fallbackUsed = true;
                saveInfo.message = string(ME.message);
            else
                rethrow(ME);
            end
        end
    end

    EEGout = pop_saveset(EEG, ...
        'filename', outputName, ...
        'filepath', outDir);
    saveInfo.modeUsed = "default_after_fallback";
end

function tf = is_savemode_related_error(ME)
    msg = lower(string(ME.message));
    tf = contains(msg, 'savemode') || ...
         contains(msg, 'save mode') || ...
         contains(msg, 'unknown parameter') || ...
         contains(msg, 'unrecognized parameter') || ...
         contains(msg, 'unrecognized function or variable') || ...
         contains(msg, 'invalid parameter') || ...
         contains(msg, 'wrong value');
end

function [ok, msg, details] = reload_check_microstate_file( ...
    fileToLoadName, outDir, expectedInfo, expectedIntegrity, category, cfg, expectedOutputName, expectedOutputDir)

    if nargin < 7 || isempty(expectedOutputName)
        expectedOutputName = fileToLoadName;
    end
    if nargin < 8 || isempty(expectedOutputDir)
        expectedOutputDir = outDir;
    end

    details = initialize_reload_details();

    try
        EEGcheck = pop_loadset('filename', fileToLoadName, 'filepath', outDir);
        if cfg.reloadCheckDataSummary && expectedIntegrity.hasNumericData
            EEGcheck = force_load_numeric_data_if_possible(EEGcheck, fileToLoadName, outDir);
        end
        EEGcheck = eeg_checkset(EEGcheck);
        checkInfo = classify_microstate_set(EEGcheck, cfg);

        if cfg.reloadCheckMSInfo
            [msOK, msMsg] = check_reloaded_msinfo(expectedInfo, checkInfo, category);
            details.msinfoCheckMessage = string(msMsg);
            if ~msOK
                error(msMsg);
            end
        else
            details.msinfoCheckMessage = "not_checked";
        end

        if cfg.reloadCheckMetadata
            [metaOK, metaMsg] = check_reloaded_metadata(EEGcheck, category, expectedOutputName, expectedOutputDir);
            details.metadataCheckMessage = string(metaMsg);
            if ~metaOK
                error(metaMsg);
            end
        else
            details.metadataCheckMessage = "not_checked";
        end

        actualIntegrity = capture_eeg_integrity(EEGcheck, cfg);

        if cfg.reloadCheckBasicEEGIdentity
            [basicOK, basicMsg] = compare_basic_eeg_identity(expectedIntegrity, actualIntegrity, cfg);
            details.basicIdentityCheckMessage = string(basicMsg);
            if ~basicOK
                error(basicMsg);
            end
        else
            details.basicIdentityCheckMessage = "not_checked";
        end

        if cfg.reloadCheckDataSummary
            [summaryOK, summaryMsg] = compare_data_summary(expectedIntegrity, actualIntegrity, cfg);
            details.dataSummaryCheckMessage = string(summaryMsg);
            if ~summaryOK
                error(summaryMsg);
            end
        else
            details.dataSummaryCheckMessage = "not_checked";
        end

        ok = true;
        msg = 'PASS';

    catch ME
        ok = false;
        msg = ME.message;
    end
end

function details = initialize_reload_details()
    details = struct();
    details.msinfoCheckMessage = "";
    details.metadataCheckMessage = "";
    details.basicIdentityCheckMessage = "";
    details.dataSummaryCheckMessage = "";
end

function [ok, msg] = check_reloaded_msinfo(expectedInfo, checkInfo, category)
    ok = false;
    category = char(string(category));

    if expectedInfo.hasMSInfo && ~checkInfo.hasMSInfo
        msg = 'Reloaded set does not contain a usable msinfo struct.';
        return;
    end

    if expectedInfo.hasMSMaps
        if ~checkInfo.hasMSMaps
            msg = 'Reloaded set does not contain usable msinfo.MSMaps.';
            return;
        end
        if ~isempty(expectedInfo.mapClasses) && ~all(ismember(expectedInfo.mapClasses, checkInfo.mapClasses))
            msg = 'Reloaded set is missing one or more expected MSMaps class entries.';
            return;
        end
    end

    switch category
        case 'individual_backfit_completed'
            if ~expectedInfo.hasMSStats
                msg = 'Internal validation error: expectedInfo lacks valid MSStats for individual_backfit_completed.';
                return;
            end
            if ~checkInfo.hasMSStats
                msg = 'Reloaded individual completed set does not contain valid msinfo.MSStats.';
                return;
            end
            if ~isempty(expectedInfo.statsClasses) && ~all(ismember(expectedInfo.statsClasses, checkInfo.statsClasses))
                msg = 'Reloaded individual completed set is missing one or more expected MSStats class entries.';
                return;
            end

        case 'template_map_set'
            if ~expectedInfo.hasMSMaps
                msg = 'Internal validation error: expectedInfo lacks usable MSMaps for template_map_set.';
                return;
            end
            if ~expectedInfo.hasChildren
                msg = 'Internal validation error: expectedInfo lacks msinfo.children for template_map_set.';
                return;
            end
            if ~checkInfo.hasMSMaps
                msg = 'Reloaded template map set does not contain usable msinfo.MSMaps.';
                return;
            end
            if ~checkInfo.hasChildren
                msg = 'Reloaded template map set does not contain msinfo.children.';
                return;
            end

        case 'individual_maps_only'
            if ~expectedInfo.hasMSMaps
                msg = 'Internal validation error: expectedInfo lacks usable MSMaps for individual_maps_only.';
                return;
            end
            if ~checkInfo.hasMSMaps
                msg = 'Reloaded individual map-only set does not contain usable msinfo.MSMaps.';
                return;
            end

        case 'dynamics_set'
            if ~expectedInfo.isDynamicsSet
                msg = 'Internal validation error: expectedInfo is not classified as dynamics_set.';
                return;
            end
            if ~checkInfo.isDynamicsSet
                msg = 'Reloaded dynamics set was not classified as a dynamics set.';
                return;
            end
            if expectedInfo.hasMSStats
                if ~checkInfo.hasMSStats
                    msg = 'Reloaded dynamics set does not contain the expected valid msinfo.MSStats.';
                    return;
                end
                if ~isempty(expectedInfo.statsClasses) && ~all(ismember(expectedInfo.statsClasses, checkInfo.statsClasses))
                    msg = 'Reloaded dynamics set is missing one or more expected MSStats class entries.';
                    return;
                end
            end

        otherwise
            msg = sprintf('Internal validation error: unsupported saved category for msinfo reload check: %s.', category);
            return;
    end

    ok = true;
    msg = 'PASS';
end

function [ok, msg] = check_reloaded_metadata(EEGcheck, category, expectedOutputName, expectedOutputDir)
    ok = false;

    if ~isfield(EEGcheck, 'etc') || ~isstruct(EEGcheck.etc) || ...
            ~isfield(EEGcheck.etc, 'microstate_completed_save') || ...
            isempty(EEGcheck.etc.microstate_completed_save) || ...
            ~isstruct(EEGcheck.etc.microstate_completed_save)
        msg = 'Reloaded set does not contain EEG.etc.microstate_completed_save.';
        return;
    end

    meta = EEGcheck.etc.microstate_completed_save;

    if ~isfield(meta, 'category') || ~strcmp(char(string(meta.category)), category)
        msg = 'Reloaded metadata category does not match the saved category.';
        return;
    end

    if ~isfield(meta, 'output_file') || ~strcmp(char(string(meta.output_file)), expectedOutputName)
        msg = 'Reloaded metadata output_file does not match the expected output filename.';
        return;
    end

    if ~isfield(meta, 'output_directory') || ~strcmp(char(string(meta.output_directory)), expectedOutputDir)
        msg = 'Reloaded metadata output_directory does not match the expected output directory.';
        return;
    end

    ok = true;
    msg = 'PASS';
end

function integrity = capture_eeg_integrity(EEG, cfg)
    integrity = struct();
    integrity.nbchan = get_numeric_scalar_field(EEG, 'nbchan');
    integrity.pnts = get_numeric_scalar_field(EEG, 'pnts');
    integrity.trials = get_numeric_scalar_field(EEG, 'trials');
    integrity.srate = get_numeric_scalar_field(EEG, 'srate');
    integrity.xmin = get_numeric_scalar_field(EEG, 'xmin');
    integrity.xmax = get_numeric_scalar_field(EEG, 'xmax');
    integrity.chanLabels = get_channel_labels(EEG);
    integrity.hasNumericData = false;
    integrity.dataClass = '';
    integrity.dataSize = [];
    integrity.dataSummary = initialize_data_summary();

    if isstruct(EEG) && isfield(EEG, 'data') && ~isempty(EEG.data) && (isnumeric(EEG.data) || islogical(EEG.data))
        integrity.hasNumericData = true;
        integrity.dataClass = class(EEG.data);
        integrity.dataSize = size(EEG.data);
        if cfg.reloadCheckDataSummary && numel(EEG.data) <= cfg.maxDataElementsForSummary
            integrity.dataSummary = compute_data_summary(EEG.data);
        else
            integrity.dataSummary.message = 'not_computed_due_to_size_or_configuration';
        end
    elseif isstruct(EEG) && isfield(EEG, 'data')
        try
            integrity.dataClass = class(EEG.data);
        catch
            integrity.dataClass = 'unknown';
        end
        integrity.dataSummary.message = 'not_numeric_or_not_loaded';
    end
end

function labels = get_channel_labels(EEG)
    labels = strings(0, 1);
    if ~isstruct(EEG) || ~isfield(EEG, 'chanlocs') || isempty(EEG.chanlocs) || ~isstruct(EEG.chanlocs)
        return;
    end

    try
        if isfield(EEG.chanlocs, 'labels')
            labels = string({EEG.chanlocs.labels});
            labels = labels(:);
        end
    catch
        labels = strings(0, 1);
    end
end

function tf = has_microstate_class_like_channel_labels(EEG, nbchan, cfg)
    tf = false;
    labels = get_channel_labels(EEG);
    if isempty(labels)
        return;
    end

    labels = strtrim(labels(:));
    labels = labels(strlength(labels) > 0);
    if isempty(labels)
        return;
    end

    if isfinite(nbchan) && nbchan > 0 && numel(labels) ~= nbchan
        return;
    end

    patterns = { ...
        '^[A-Z]$', ...
        '^MS\s*\d+$', ...
        '^MS\s*[A-Z]$', ...
        '^Microstate\s*\d+$', ...
        '^Microstate\s*[A-Z]$', ...
        '^Class\s*\d+$', ...
        '^Class\s*[A-Z]$'};

    matchCount = 0;
    for i = 1:numel(labels)
        labelChar = char(labels(i));
        thisMatch = false;
        for ptn = 1:numel(patterns)
            if ~isempty(regexp(labelChar, patterns{ptn}, 'once', 'ignorecase'))
                thisMatch = true;
                break;
            end
        end
        if thisMatch
            matchCount = matchCount + 1;
        end
    end

    minFraction = 0.80;
    if nargin >= 3 && isstruct(cfg) && isfield(cfg, 'minDynamicsClassLikeChannelLabelFraction') && ...
            isnumeric(cfg.minDynamicsClassLikeChannelLabelFraction) && isscalar(cfg.minDynamicsClassLikeChannelLabelFraction) && ...
            isfinite(cfg.minDynamicsClassLikeChannelLabelFraction) && cfg.minDynamicsClassLikeChannelLabelFraction > 0
        minFraction = min(1, max(0, double(cfg.minDynamicsClassLikeChannelLabelFraction)));
    end
    tf = matchCount >= max(1, ceil(minFraction * numel(labels)));
end

function summary = initialize_data_summary()
    summary = struct();
    summary.computed = false;
    summary.message = '';
    summary.class = '';
    summary.size = [];
    summary.numel = NaN;
    summary.finiteCount = NaN;
    summary.nanCount = NaN;
    summary.infCount = NaN;
    summary.sum = NaN;
    summary.absSum = NaN;
    summary.sqSum = NaN;
end

function summary = compute_data_summary(data)
    summary = initialize_data_summary();
    summary.computed = true;
    summary.message = 'PASS';
    summary.class = class(data);
    summary.size = size(data);
    summary.numel = numel(data);

    d = double(data(:));
    summary.nanCount = sum(isnan(d));
    summary.infCount = sum(isinf(d));
    finiteMask = isfinite(d);
    summary.finiteCount = sum(finiteMask);

    if any(finiteMask)
        df = d(finiteMask);
        summary.sum = sum(df);
        summary.absSum = sum(abs(df));
        summary.sqSum = sum(df .* df);
    else
        summary.sum = NaN;
        summary.absSum = NaN;
        summary.sqSum = NaN;
    end
end

function [ok, msg] = compare_basic_eeg_identity(expected, actual, ~)
    ok = false;
    problems = strings(0, 1);

    scalarFields = {'nbchan', 'pnts', 'trials'};
    for i = 1:numel(scalarFields)
        f = scalarFields{i};
        expectedHasValue = isfield(expected, f) && isfinite(expected.(f));
        actualHasValue = isfield(actual, f) && isfinite(actual.(f));

        if expectedHasValue && ~actualHasValue
            problems(end+1, 1) = sprintf('%s was present before save/check but missing afterward: expected %g.', ...
                f, expected.(f));
        elseif ~expectedHasValue && actualHasValue
            problems(end+1, 1) = sprintf('%s was absent before save/check but present afterward: actual %g.', ...
                f, actual.(f));
        elseif expectedHasValue && actualHasValue && expected.(f) ~= actual.(f)
            problems(end+1, 1) = sprintf('%s changed: expected %g, actual %g.', f, expected.(f), actual.(f));
        end
    end

    expectedHasSrate = isfield(expected, 'srate') && isfinite(expected.srate);
    actualHasSrate = isfield(actual, 'srate') && isfinite(actual.srate);
    if expectedHasSrate && ~actualHasSrate
        problems(end+1, 1) = sprintf('srate was present before save/check but missing afterward: expected %.15g.', ...
            expected.srate);
    elseif ~expectedHasSrate && actualHasSrate
        problems(end+1, 1) = sprintf('srate was absent before save/check but present afterward: actual %.15g.', ...
            actual.srate);
    elseif expectedHasSrate && actualHasSrate
        tol = max(1e-12, abs(expected.srate) * 1e-12);
        if abs(expected.srate - actual.srate) > tol
            problems(end+1, 1) = sprintf('srate changed: expected %.15g, actual %.15g.', expected.srate, actual.srate);
        end
    end

    if ~isempty(expected.chanLabels)
        if isempty(actual.chanLabels)
            problems(end+1, 1) = 'channel labels were present before save/check but missing afterward.';
        elseif numel(expected.chanLabels) ~= numel(actual.chanLabels) || any(expected.chanLabels ~= actual.chanLabels)
            problems(end+1, 1) = 'channel label/order mismatch.';
        end
    elseif ~isempty(actual.chanLabels)
        problems(end+1, 1) = 'channel labels were absent before save/check but present afterward.';
    end

    if actual.hasNumericData
        actualSize = actual.dataSize;
        if isempty(actualSize) || numel(actualSize) < 2
            problems(end+1, 1) = sprintf('actual numeric EEG.data has invalid size vector: %s.', mat2str(actualSize));
        elseif isfinite(actual.nbchan) && isfinite(actual.pnts) && isfinite(actual.trials)
            if actualSize(1) ~= actual.nbchan || actualSize(2) ~= actual.pnts
                problems(end+1, 1) = sprintf('actual data size is incompatible with nbchan/pnts: size=%s, nbchan=%g, pnts=%g.', ...
                    mat2str(actualSize), actual.nbchan, actual.pnts);
            end
            if actual.trials > 1
                if numel(actualSize) < 3 || actualSize(3) ~= actual.trials
                    problems(end+1, 1) = sprintf('actual data size is incompatible with trials: size=%s, trials=%g.', ...
                        mat2str(actualSize), actual.trials);
                end
            elseif numel(actualSize) >= 3 && actualSize(3) > 1
                problems(end+1, 1) = sprintf('actual data has a third dimension although trials<=1: size=%s, trials=%g.', ...
                    mat2str(actualSize), actual.trials);
            end
        else
            problems(end+1, 1) = sprintf(['actual numeric EEG.data is loaded but cannot be checked against ', ...
                'nbchan/pnts/trials because one or more scalar identity fields are missing: ', ...
                'nbchan=%g, pnts=%g, trials=%g.'], actual.nbchan, actual.pnts, actual.trials);
        end
    end

    if expected.hasNumericData && ~actual.hasNumericData
        problems(end+1, 1) = sprintf(['numeric/logical EEG.data was present before save/check but was not ', ...
            'numeric/logical afterward; actual data class=%s.'], actual.dataClass);
    elseif expected.hasNumericData && actual.hasNumericData
        if ~isequal(expected.dataSize, actual.dataSize)
            problems(end+1, 1) = sprintf('numeric EEG.data size changed: expected %s, actual %s.', ...
                mat2str(expected.dataSize), mat2str(actual.dataSize));
        end
    end

    if isempty(problems)
        ok = true;
        msg = 'PASS';
    else
        msg = char(strjoin(problems, ' '));
    end
end

function [ok, msg] = compare_data_summary(expected, actual, cfg)
    ok = true;

    if ~expected.dataSummary.computed
        msg = ['not_checked_expected_data_summary_' expected.dataSummary.message];
        return;
    end
    if ~actual.dataSummary.computed
        ok = false;
        msg = ['actual_data_summary_not_available_' actual.dataSummary.message];
        return;
    end

    problems = strings(0, 1);

    if expected.dataSummary.numel ~= actual.dataSummary.numel
        problems(end+1, 1) = sprintf('numel changed: expected %g, actual %g.', ...
            expected.dataSummary.numel, actual.dataSummary.numel);
    end
    if expected.dataSummary.nanCount ~= actual.dataSummary.nanCount
        problems(end+1, 1) = sprintf('NaN count changed: expected %g, actual %g.', ...
            expected.dataSummary.nanCount, actual.dataSummary.nanCount);
    end
    if expected.dataSummary.infCount ~= actual.dataSummary.infCount
        problems(end+1, 1) = sprintf('Inf count changed: expected %g, actual %g.', ...
            expected.dataSummary.infCount, actual.dataSummary.infCount);
    end

    isPrecisionDowncast = ~strcmp(expected.dataSummary.class, actual.dataSummary.class);
    relTolEff = cfg.dataSummaryRelativeTolerance;
    if isPrecisionDowncast
        relTolEff = max(relTolEff, 1e-5);
    end
    sumScale = max(expected.dataSummary.absSum, actual.dataSummary.absSum);
    sumAbsTol = max(cfg.dataSummaryAbsoluteTolerance, relTolEff * sumScale);

    if ~nearly_equal(expected.dataSummary.sum, actual.dataSummary.sum, sumAbsTol, relTolEff)
        problems(end+1, 1) = sprintf('sum changed: expected %.15g, actual %.15g.', ...
            expected.dataSummary.sum, actual.dataSummary.sum);
    end

    numericFields = {'absSum', 'sqSum'};
    for i = 1:numel(numericFields)
        f = numericFields{i};
        if ~nearly_equal(expected.dataSummary.(f), actual.dataSummary.(f), ...
                cfg.dataSummaryAbsoluteTolerance, relTolEff)
            problems(end+1, 1) = sprintf('%s changed: expected %.15g, actual %.15g.', ...
                f, expected.dataSummary.(f), actual.dataSummary.(f));
        end
    end

    if isempty(problems)
        msg = 'PASS';
    else
        ok = false;
        msg = char(strjoin(problems, ' '));
    end
end

function tf = nearly_equal(a, b, absTol, relTol)
    if isnan(a) && isnan(b)
        tf = true;
        return;
    end
    if isinf(a) || isinf(b)
        tf = isequal(a, b);
        return;
    end
    tf = abs(a - b) <= max(absTol, relTol * max(abs(a), abs(b)));
end

function existsPair = output_pair_exists(setPath)
    existsPair = exist(setPath, 'file') == 2 || exist(paired_fdt_path(setPath), 'file') == 2;
end

function fdtPath = paired_fdt_path(setPath)
    [folder, base, ~] = fileparts(setPath);
    fdtPath = fullfile(folder, [base '.fdt']);
end

function remove_output_pair_if_exists(setPath, outDir)
    [parent, ~, ext] = fileparts(char(canonical_output_path(setPath)));
    if canonical_output_path(parent) ~= canonical_output_path(outDir) || ~strcmpi(ext,'.set') || ...
            any(contains(string(setPath),["*","?"]))
        error('Refusing to remove files outside the active archive directory.');
    end
    try
        if exist(setPath, 'file') == 2
            delete(setPath);
        end
    catch ME
        warning('MicrostateArchive:CleanupSetFailed', 'Could not delete %s: %s', setPath, ME.message);
    end

    fdtPath = paired_fdt_path(setPath);
    try
        if exist(fdtPath, 'file') == 2
            delete(fdtPath);
        end
    catch ME
        warning('MicrostateArchive:CleanupFdtFailed', 'Could not delete %s: %s', fdtPath, ME.message);
    end
end

function rec = initialize_save_record()
    rec = struct();
    rec.Index = NaN;
    rec.SetName = "";
    rec.OriginalFilename = "";
    rec.OriginalFilepath = "";
    rec.Status = "";
    rec.Category = "";
    rec.Reason = "";
    rec.OutputDirectory = "";
    rec.OutputFile = "";
    rec.OutputPath = "";
    rec.TempOutputPath = "";
    rec.SaveStrategy = "";
    rec.SaveModeRequested = "";
    rec.SaveModeUsed = "";
    rec.SaveModeFallbackUsed = false;
    rec.HasMSInfo = false;
    rec.HasMSMaps = false;
    rec.HasMSStats = false;
    rec.HasChildren = false;
    rec.IsDynamicsSet = false;
    rec.MapClasses = "";
    rec.StatsClasses = "";
    rec.MapValidation = "";
    rec.StatsValidation = "";
    rec.DynamicsEvidence = "";
    rec.Srate = NaN;
    rec.Channels = NaN;
    rec.Pnts = NaN;
    rec.Trials = NaN;
    rec.EegChecksetCoreIntegrity = "";
    rec.EegChecksetMicrostatePayload = "";
    rec.ReloadCheck = false;
    rec.ReloadMessage = "";
    rec.MetadataReloadCheck = "";
    rec.BasicIdentityReloadCheck = "";
    rec.DataSummaryReloadCheck = "";
    rec.MSInfoReloadCheck = "";
    rec.ErrorStack = "";
end

function txt = get_eeg_text_field(EEG, fieldName)
    txt = "";
    if isstruct(EEG) && isfield(EEG, fieldName) && ~isempty(EEG.(fieldName))
        try
            s = string(EEG.(fieldName));
            s = s(:);
            s = s(strlength(strtrim(s)) > 0);
            if ~isempty(s)
                txt = strjoin(s, "; ");
            end
        catch
            txt = "";
        end
    end
end

function x = get_numeric_scalar_field(EEG, fieldName)
    x = NaN;
    if isstruct(EEG) && isfield(EEG, fieldName) && ~isempty(EEG.(fieldName)) && ...
            isnumeric(EEG.(fieldName)) && isscalar(EEG.(fieldName)) && isfinite(double(EEG.(fieldName)))
        x = double(EEG.(fieldName));
    end
end

function s = join_numbers(x)
    if isempty(x)
        s = "";
    else
        s = string(strjoin(compose('%d', x(:).'), ','));
    end
end

function s = format_exception_stack(stackInfo)
    if isempty(stackInfo)
        s = '';
        return;
    end

    lines = strings(numel(stackInfo), 1);
    for i = 1:numel(stackInfo)
        lines(i) = sprintf('%s | %s | line %d', ...
            stackInfo(i).file, stackInfo(i).name, stackInfo(i).line);
    end
    s = char(strjoin(lines, newline));
end

function print_status_breakdown(records, statusValue)
    statusList = [records.Status];
    idx = statusList == statusValue;
    if ~any(idx)
        return;
    end

    categories = [records(idx).Category];
    uniqueCategories = unique(categories);

    fprintf('\n%s breakdown by Category:\n', upper(char(statusValue)));
    for i = 1:numel(uniqueCategories)
        c = uniqueCategories(i);
        fprintf('  %-40s : %d\n', char(c), sum(categories == c));
    end

    if statusValue == "skipped" || statusValue == "error"
        reasons = [records(idx).Reason];
        uniqueReasons = unique(reasons);
        fprintf('%s breakdown by Reason:\n', upper(char(statusValue)));
        for i = 1:numel(uniqueReasons)
            r = uniqueReasons(i);
            if strlength(r) == 0
                r = "<empty>";
            end
            fprintf('  %-80s : %d\n', char(r), sum(reasons == uniqueReasons(i)));
        end
    end
end

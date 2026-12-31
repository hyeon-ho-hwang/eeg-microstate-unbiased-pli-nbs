function summaryTable = extract_qc_ranked_90s_segments()
% extract_qc_ranked_90s_segments.m
% Quality-stratified 90-s resting-state EEG segment extraction enforcing the
% canonical 62-channel montage (1-40 Hz, 128 Hz, REST-referenced) with multi-metric
% ranking, post-save reload verification, and structured QC summary export.
% Dependencies: EEGLAB and Signal Processing Toolbox.

fprintf('========== QC-Stratified 90-s Resting-State EEG Segment Extraction ==========%s', newline);
fprintf('Start time: %s%s%s', char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), newline, newline);

cfg = struct();

cfg.inputSetDirectory = fullfile('data', 'preprocessed_set');

cfg.outputSetDirectory = fullfile(cfg.inputSetDirectory, 'seg90qc_set');

cfg.outputSuffix = '_seg90qc';
cfg.outputSetTag = 'seg90qc';
cfg.metadataFieldName = 'seg90qc';
cfg.legacyMetadataFieldName = 'quality_stratified_90s_segment';
cfg.writeLegacyMetadataAlias = true;
cfg.overwriteExisting = false;

cfg.segmentLengthSec = 90;
cfg.candidateStepSec = 1;

cfg.expectedSamplingRateHz = 128;
cfg.samplingRateToleranceHz = 1e-3;
cfg.enforceExpectedSamplingRate = true;
cfg.expectedBandpassHz = [1 40];
cfg.expectedReferenceType = 'REST';
cfg.expectedChannelCount = 62;
cfg.enforceExpectedChannelCount = true;
cfg.expectedChannelLabels = [ ...
    "FP1","FPZ","FP2","AF3","AF4", ...
    "F7","F5","F3","F1","FZ","F2","F4","F6","F8", ...
    "FT7","FC5","FC3","FC1","FCZ","FC2","FC4","FC6","FT8", ...
    "T7","C5","C3","C1","CZ","C2","C4","C6","T8", ...
    "TP7","CP5","CP3","CP1","CPZ","CP2","CP4","CP6","TP8", ...
    "P7","P5","P3","P1","PZ","P2","P4","P6","P8", ...
    "PO7","PO5","PO3","POZ","PO4","PO6","PO8", ...
    "CB1","O1","OZ","O2","CB2"];
cfg.enforceExpectedChannelLabels = true;
cfg.enforceUpstreamFinalMontageMetadata = true;
cfg.enforceExpectedBandpassMetadata = true;
cfg.enforceBandpassMetadataPresence = true;
cfg.warnIfBandpassMetadataMissing = false;
cfg.enforceExpectedReferenceMetadata = true;
cfg.allowMissingReferenceMetadata = false;
cfg.warnIfReferenceMetadataMissing = false;

cfg.usePreprocessingSummaryCrossCheck = true;
cfg.preprocessingSummaryFile = fullfile(cfg.inputSetDirectory, 'preprocessing_qc_summary.xlsx');
cfg.requirePreprocessingSummaryFile = false;
cfg.enforcePreprocessingSummaryMatch = true;
cfg.enforcePreprocessingSummaryRequiredColumns = true;
cfg.preprocessingSummaryRequiredColumns = {'Status','OutputFile','SrateAfterResampling', ...
    'DurationAfterResamplingSec','SelectedChannels','FinalReference','BandpassHz','FinalMontageOK'};
cfg.preprocessingSummaryDurationToleranceSec = 1 / cfg.expectedSamplingRateHz;

cfg.requireContinuousData = true;
cfg.requireFiniteData = true;
cfg.resetSelectedSegmentTimeToZero = true;
cfg.segmentTimeMetadataConvention = 'sample_origin_and_eeglab_xmin_adjusted';
cfg.selectionPolicy = 'maximum_raw_score_with_qc_tiers';
cfg.saveHighestScoringFlaggedSegment = true;
cfg.selectionDataTolerance = 1e-6;
cfg.useDirectMatLoadingFallback = false;
cfg.discardEventMetadata = true;
cfg.excludePreviouslyExtractedSetFiles = true;
cfg.selfCheckReloadSavedSet = true;
cfg.selfCheckReloadDataIdentity = true;
cfg.requireSummaryCsvFile = true;
cfg.requireSummaryXlsxFile = true;
cfg.assumedDataUnit = 'microvolt';
cfg.warnIfAmplitudeScaleSuspicious = true;
cfg.amplitudeScaleWarningQuantile = 99.9;
cfg.amplitudeScaleExpectedRangeMicrovolt = [1 5000];

cfg.absoluteAmplitudeQuantileThresholdMicrovolt = 90;
cfg.peakToPeakAmplitudeThresholdMicrovolt = 120;

cfg.quality = struct();
cfg.quality.kurtosisMaxDeviation = 5;
cfg.quality.nearFlatVarianceAbsoluteThresholdMicrovoltSquared = 1e-12;
cfg.quality.nearFlatVarianceRelativeTolerance = 1e-10;
cfg.quality.flatChannelPassRatio = 1.00;
cfg.quality.spectralSlopeRange = [-2.5, -0.5];
cfg.quality.spectralPassRatio = 0.80;
cfg.quality.varianceWithinRatio = 0.80;
cfg.quality.gradientZThreshold = 6;
cfg.quality.weights = struct( ...
    'amplitude', 0.30, ...
    'variance',  0.20, ...
    'kurtosis',  0.20, ...
    'spectral',  0.15, ...
    'gradient',  0.15);

cfg.quality.prescreenAmplitudeQuantile = 99.9;
cfg.quality.prescreenAmplitudePassRatio = 0.90;
cfg.quality.prescreenActsAsHardGate = false;

cfg.quality.fullAmplitudeWindowSec = 0.20;
cfg.quality.fullAmplitudeStepSec = 0.05;
cfg.quality.fullAmplitudePassRatio = 0.90;
cfg.quality.kurtosisPassRatio = 0.90;

cfg.quality.spectralFrequencyRangeHz = [2 35];
cfg.quality.excludeAlpha = true;
cfg.quality.alphaMaskRangeHz = [8 12];

cfg.quality.gradientUseBandlimit = true;
cfg.quality.gradientBandHz = [1 40];
cfg.quality.gradientFilterDesignOrder = 2;
cfg.quality.gradientQuantile = 99.9;
cfg.quality.gradientPassRatio = 0.80;

cfg.qcLog = struct();
cfg.qcLog.enable = true;
cfg.qcLog.printPrescreen = true;
cfg.qcLog.printFullQC = true;
cfg.qcLog.maxExamples = 5;
cfg.enableDiaryLog = false;

validate_analysis_configuration(cfg);
validate_matlab_execution_environment(cfg);
cfg.provenance = collect_segment_extraction_provenance(cfg);
if ~exist(cfg.outputSetDirectory, 'dir')
    mkdir(cfg.outputSetDirectory);
elseif ~cfg.overwriteExisting && ~isempty(setdiff({dir(cfg.outputSetDirectory).name}, {'.','..'}))
    error('EEGSegmentExtraction:OutputExists', 'Select an empty segment output directory to avoid mixing batches.');
end

logFile = '';
if cfg.enableDiaryLog
    logFile = fullfile(cfg.outputSetDirectory, ...
        sprintf('seg90qc_log_%s.txt', char(datetime('now','Format','yyyyMMdd_HHmmss'))));
    if strcmpi(get(groot,'Diary'), 'on'), error('Close the active MATLAB diary before logging.'); end
    diary(logFile);
    stopDiary = onCleanup(@() diary('off'));
end

preprocSummary = load_preprocessing_summary_table(cfg);

fprintf('Input folder : %s%s', cfg.inputSetDirectory, newline);
fprintf('Output folder: %s%s', cfg.outputSetDirectory, newline);
fprintf('Prescreen absolute-amplitude quantile threshold: %.2f uV at %.1f%% quantile%s', ...
    cfg.absoluteAmplitudeQuantileThresholdMicrovolt, cfg.quality.prescreenAmplitudeQuantile, newline);
fprintf('Full-QC moving-window peak-to-peak threshold: %.2f uV%s', ...
    cfg.peakToPeakAmplitudeThresholdMicrovolt, newline);
fprintf('Spectral slope fitting range: %.1f-%.1f Hz%s', ...
    cfg.quality.spectralFrequencyRangeHz(1), cfg.quality.spectralFrequencyRangeHz(2), newline);
fprintf('Selection policy: save the highest-scoring 90-s segment for each structurally valid dataset; full-QC failures are retained as QC-flagged.%s%s', newline, newline);

setFileNames = list_input_set_files(cfg);
if isempty(setFileNames)
    if cfg.enableDiaryLog; diary off; end
    error('No eligible input .set files were found in: %s', cfg.inputSetDirectory);
end
nFiles = numel(setFileNames);
fprintf('Found %d eligible input .set file(s).%s%s', nFiles, newline, newline);

results = repmat(initialize_extraction_result(), nFiles, 1);

overallTic = tic;
for iFile = 1:nFiles
    results(iFile) = process_preprocessed_eeg_file(setFileNames{iFile}, iFile, nFiles, cfg, preprocSummary);
end

totalTimeSec = toc(overallTic);

summaryTable = summarize_segment_extraction_results(results);
summaryBase = sprintf('seg90qc_summary_%s', char(datetime('now','Format','yyyyMMdd_HHmmss')));
summaryMatFile  = fullfile(cfg.outputSetDirectory, [summaryBase '.mat']);
summaryCsvFile  = fullfile(cfg.outputSetDirectory, [summaryBase '.csv']);
summaryXlsxFile = fullfile(cfg.outputSetDirectory, [summaryBase '.xlsx']);
summaryFiles = struct('mat', summaryMatFile, 'csv', summaryCsvFile, ...
    'xlsx', summaryXlsxFile, 'xlsxSheet', 'Seg90QC', 'log', logFile);

save(summaryMatFile, 'results', 'summaryTable', 'cfg', 'preprocSummary', ...
    'totalTimeSec', 'summaryMatFile', 'summaryCsvFile', 'summaryXlsxFile', ...
    'summaryFiles', 'logFile', '-v7.3');
summaryWriteReport = write_summary_tables(summaryTable, summaryCsvFile, summaryXlsxFile, cfg);

selfCheckReport = evaluate_internal_consistency(results, cfg, summaryTable, summaryFiles, summaryWriteReport);
save(summaryMatFile, 'results', 'summaryTable', 'cfg', 'preprocSummary', 'totalTimeSec', ...
    'selfCheckReport', 'summaryMatFile', 'summaryCsvFile', 'summaryXlsxFile', ...
    'summaryFiles', 'summaryWriteReport', 'logFile', '-v7.3');

nAccepted = sum(strcmp({results.status}, 'qc_accepted'));
nFlagged = sum(strcmp({results.status}, 'qc_flagged'));
isPolicyNoOutput = strcmp({results.selectionStatus}, 'qc_policy_no_output');
nStructuralRejected = sum(strcmp({results.status}, 'qc_rejected_structural') & ~isPolicyNoOutput);
nPolicyNoOutput = sum(isPolicyNoOutput);
nFailed = sum(strcmp({results.status}, 'error'));
nSaved = nAccepted + nFlagged;

fprintf('%s========== Segment-selection summary ==========%s', newline, newline);
fprintf('Saved segments                 : %d/%d%s', nSaved, nFiles, newline);
fprintf('QC-accepted segments           : %d/%d%s', nAccepted, nFiles, newline);
fprintf('QC-flagged segments            : %d/%d%s', nFlagged, nFiles, newline);
fprintf('Structural QC rejections       : %d/%d%s', nStructuralRejected, nFiles, newline);
fprintf('Configured QC-policy no-output : %d/%d%s', nPolicyNoOutput, nFiles, newline);
fprintf('Runtime errors                 : %d/%d%s', nFailed, nFiles, newline);
fprintf('Total processing time         : %.2f min%s', totalTimeSec/60, newline);
fprintf('Summary MAT                   : %s%s', summaryMatFile, newline);
fprintf('Summary CSV                   : %s%s', summaryCsvFile, newline);
if exist(summaryXlsxFile, 'file') == 2
    fprintf('Summary XLSX                  : %s%s', summaryXlsxFile, newline);
end
if ~isempty(logFile)
    fprintf('Log file                      : %s%s', logFile, newline);
end
fprintf('Self-check status             : %s%s', selfCheckReport.status, newline);
fprintf('End time                      : %s%s', char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), newline);

if cfg.enableDiaryLog
    diary off;
end
if nFailed > 0 || nSaved == 0 || ~strcmp(selfCheckReport.status, 'PASS')
    error('EEGSegmentExtraction:IncompleteBatch', 'Review extraction errors, exclusions and self-checks before continuing.');
end
end

function setFileNames = list_input_set_files(cfg)
    setInfo = dir(fullfile(cfg.inputSetDirectory, '*.set'));
    setFileNames = sort({setInfo.name});
    if isfield(cfg, 'excludePreviouslyExtractedSetFiles') && cfg.excludePreviouslyExtractedSetFiles
        outputSuffix = lower(char(string(cfg.outputSuffix)));
        outputTag = lower(char(string(cfg.outputSetTag)));
        legacyOutputToken = 'quality_stratified_90s';
        keep = true(size(setFileNames));
        for k = 1:numel(setFileNames)
            [~, baseName, ~] = fileparts(setFileNames{k});
            baseNameLower = lower(baseName);
            keep(k) = ~endsWith(baseNameLower, outputSuffix) && ...
                      ~endsWith(baseNameLower, ['_' outputTag]) && ...
                      ~contains(baseNameLower, legacyOutputToken);
        end
        excluded = setFileNames(~keep);
        setFileNames = setFileNames(keep);
        if ~isempty(excluded)
            fprintf('Excluded %d files matching prior extraction patterns from input scan.%s', numel(excluded), newline);
        end
    end
end

function metadataField = get_segment_metadata_field_name(cfg)
    if isfield(cfg, 'metadataFieldName') && ~isempty(cfg.metadataFieldName)
        metadataField = char(string(cfg.metadataFieldName));
    else
        metadataField = 'seg90qc';
    end
    if ~isvarname(metadataField)
        error('Invalid metadata field name: %s', metadataField);
    end
end

function prov = collect_segment_extraction_provenance(cfg)
    if nargin < 1
        cfg = struct();
    end
    fn = {'pop_loadset','pop_saveset','eeg_checkset','pwelch','hamming', ...
          'butter','filtfilt','zp2sos','sos2tf','robustfit','prctile','movmax','movmin'};
    prov = struct();
    prov.created = char(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));
    prov.matlabVersion = version;
    prov.matlabRelease = version('-release');
    prov.scriptName = mfilename;
    if isfield(cfg, 'outputSetTag')
        prov.outputSetTag = cfg.outputSetTag;
    end
    try
        prov.eeglabVersion = eeg_getversion;
    catch
        try
            prov.eeglabVersion = eeg_getversion();
        catch
            prov.eeglabVersion = '';
        end
    end
    for k = 1:numel(fn)
        try
            thisPath = which(fn{k});
            if isempty(thisPath)
                prov.(fn{k}) = '';
            else
                prov.(fn{k}) = thisPath;
            end
        catch
            prov.(fn{k}) = '';
        end
    end
end

function result = process_preprocessed_eeg_file(fileName, iFile, nFiles, cfg, preprocSummary)
    result = initialize_extraction_result();
    result.file = fileName;
    result.index = iFile;
    result.inputFile = fullfile(cfg.inputSetDirectory, fileName);

    fprintf('[%d/%d] Loading: %s%s', iFile, nFiles, fileName, newline);
    t0 = tic;

    try
        [EEG, loadInfo, loadError] = load_preprocessed_eeg_set(fileName, cfg);
        result = populate_result_from_load_info(result, loadInfo);
        if strcmp(loadInfo.method, 'direct_mat_fallback')
            fprintf('  -> LOAD FALLBACK: direct MAT loading was used after pop_loadset failed: %s%s', ...
                loadInfo.pop_loadset_error, newline);
        end
        if ~isempty(loadError)
            result.reason = loadError.message;
            result.errorStack = format_exception_stack(loadError.stack);
            result.processingTimeSec = toc(t0);
            if is_structural_rejection_exception(loadError)
                result.status = 'qc_rejected_structural';
                result.qcTier = 'qc_rejected_structural';
                fprintf('  -> STRUCTURAL EXCLUSION DURING LOADING: %s%s%s', loadError.message, newline, newline);
            else
                result.status = 'error';
                result.qcTier = 'error';
                fprintf('  -> ERROR DURING LOADING: %s%s', loadError.message, newline);
                if ~isempty(result.errorStack)
                    fprintf('  -> Stack:%s%s%s', newline, result.errorStack, newline);
                end
                fprintf('%s', newline);
            end
            return;
        end

        try
            validate_preprocessed_eeg_dataset(EEG, cfg, fileName, preprocSummary);
        catch MEval
            result.status = 'qc_rejected_structural';
            result.qcTier = 'qc_rejected_structural';
            result.reason = MEval.message;
            result.errorStack = format_exception_stack(MEval.stack);
            result.srate = get_finite_numeric_scalar_field(EEG, 'srate', NaN);
            result.nbchan = get_finite_numeric_scalar_field(EEG, 'nbchan', NaN);
            result.inputSamples = get_finite_numeric_scalar_field(EEG, 'pnts', NaN);
            if isfinite(result.inputSamples) && isfinite(result.srate) && result.srate > 0
                result.inputDurationSec = result.inputSamples / result.srate;
            end
            result.processingTimeSec = toc(t0);
            fprintf('  -> STRUCTURAL EXCLUSION: %s%s%s', MEval.message, newline, newline);
            return;
        end

        result.srate = double(EEG.srate);
        result.nbchan = double(EEG.nbchan);
        result.inputSamples = double(EEG.pnts);
        result.inputDurationSec = double(EEG.pnts) / double(EEG.srate);

        [EEGSegment, segmentInfo] = extract_selected_eeg_segment(EEG, cfg, fileName);
        if isstruct(segmentInfo)
            segmentInfo.input_load_info = create_load_audit_info(loadInfo);
        end

        if isempty(EEGSegment)
            if isstruct(segmentInfo) && isfield(segmentInfo, 'selection_status') && strcmp(segmentInfo.selection_status, 'qc_policy_no_output')
                result.status = 'qc_rejected_structural';
                result.qcTier = segmentInfo.qc_tier;
                result.reason = segmentInfo.rejection_reason;
                result.selectionStatus = segmentInfo.selection_status;
                if isfield(segmentInfo, 'selection_policy')
                    result.selectionPolicy = segmentInfo.selection_policy;
                end
                if isfield(segmentInfo, 'selection_rule')
                    result.selectionRule = segmentInfo.selection_rule;
                end
                result.policyNoOutput = true;
                result.numCandidatesTotal = segmentInfo.num_candidates_total;
                result.numCandidatesPrescreenPassed = segmentInfo.num_candidates_prescreen_passed;
                result.numCandidatesPrescreenFlagged = segmentInfo.num_candidates_prescreen_flagged;
                result.numCandidatesFullQCEvaluated = segmentInfo.num_candidates_fullqc_evaluated;
                result.numCandidatesFullQCPassed = segmentInfo.num_candidates_fullqc_passed;
                result.processingTimeSec = toc(t0);
                fprintf('  -> QC-POLICY NO-OUTPUT: %s%s%s', result.reason, newline, newline);
                return;
            end
            result.status = 'qc_rejected_structural';
            result.qcTier = 'qc_rejected_structural';
            result.reason = 'No 90-s candidate segment could be generated from the structurally valid dataset.';
            result.processingTimeSec = toc(t0);
            fprintf('  -> STRUCTURAL EXCLUSION: %s%s%s', result.reason, newline, newline);
            return;
        end

        [~, baseName, ~] = fileparts(fileName);
        outputName = [baseName, cfg.outputSuffix, '.set'];
        outputPath = fullfile(cfg.outputSetDirectory, outputName);
        fdtPath = fullfile(cfg.outputSetDirectory, [baseName, cfg.outputSuffix, '.fdt']);
        if (isfile(outputPath) || isfile(fdtPath)) && ~cfg.overwriteExisting
            error('Output file already exists and cfg.overwriteExisting=false: %s', outputPath);
        end

        EEGSegment.setname = [baseName, cfg.outputSuffix];
        EEGSegment.filename = outputName;
        EEGSegment.filepath = cfg.outputSetDirectory;
        EEGSegment = append_segment_extraction_metadata(EEGSegment, cfg, fileName, segmentInfo);

        verify_extracted_segment_integrity(EEG, EEGSegment, segmentInfo, cfg);
        EEGSegment = run_eeg_checkset_with_event_repair(EEGSegment, cfg, fileName);

        pop_saveset(EEGSegment, 'filename', outputName, 'filepath', cfg.outputSetDirectory);
        if exist(outputPath, 'file') ~= 2
            error('pop_saveset completed but output .set was not found: %s', outputPath);
        end

        postSaveReloadInfo = initialize_postsave_reload_info();
        if isfield(cfg, 'selfCheckReloadSavedSet') && cfg.selfCheckReloadSavedSet
            postSaveReloadInfo = verify_saved_segment_reload_integrity(EEG, outputName, outputPath, segmentInfo, cfg);
        end

        result = populate_result_from_segment_metadata(result, segmentInfo, outputName, outputPath);
        result.postSaveReloadChecked = postSaveReloadInfo.checked;
        result.postSaveReloadStatus = postSaveReloadInfo.status;
        result.postSaveReloadMaxAbsDiff = postSaveReloadInfo.maxAbsDiff;
        if isfield(segmentInfo, 'passed_all_full_qc') && segmentInfo.passed_all_full_qc
            result.status = 'qc_accepted';
            result.reason = '';
        else
            result.status = 'qc_flagged';
            result.reason = segmentInfo.quality_flag_summary;
        end
        result.processingTimeSec = toc(t0);

        fprintf('  -> SAVED: %s | %.2f-%.2f s [exclusive end] | score=%.4f | status=%s%s%s', ...
            outputName, result.startTimeSec, result.endTimeSecExclusive, result.selectedScore, ...
            result.status, newline, newline);

    catch ME
        result.processingTimeSec = toc(t0);
        if is_structural_rejection_exception(ME)
            result.status = 'qc_rejected_structural';
            result.qcTier = 'qc_rejected_structural';
            result.reason = ME.message;
            result.errorStack = format_exception_stack(ME.stack);
            fprintf('  -> STRUCTURAL QC REJECTION: %s%s%s', ME.message, newline, newline);
        else
            result.status = 'error';
            result.qcTier = 'error';
            result.reason = ME.message;
            result.errorStack = format_exception_stack(ME.stack);
            fprintf('  -> ERROR: %s%s', ME.message, newline);
            if ~isempty(result.errorStack)
                fprintf('  -> Stack:%s%s%s', newline, result.errorStack, newline);
            end
            fprintf('%s', newline);
        end
    end
end

function [EEGSegment, segmentInfo] = extract_selected_eeg_segment(EEG, cfg, fileName)
    [~, segmentInfo] = identify_seg90qc_segment(EEG, cfg, fileName);
    if isempty(segmentInfo) || (isstruct(segmentInfo) && isfield(segmentInfo, 'no_output') && segmentInfo.no_output)
        EEGSegment = [];
        return;
    end

    idx = segmentInfo.start_sample:segmentInfo.end_sample;
    EEGSegment = EEG;
    EEGSegment.data = EEG.data(:, idx);
    EEGSegment.pnts = numel(idx);
    EEGSegment.trials = 1;
    if cfg.resetSelectedSegmentTimeToZero
        EEGSegment.xmin = 0;
        EEGSegment.xmax = (EEGSegment.pnts - 1) / EEGSegment.srate;
        EEGSegment.times = (0:(EEGSegment.pnts-1)) / EEGSegment.srate * 1000;
    else
        if isfield(segmentInfo, 'start_time_sec_eeglab') && isfinite(segmentInfo.start_time_sec_eeglab)
            originalStartTimeSec = double(segmentInfo.start_time_sec_eeglab);
        else
            originalStartTimeSec = get_eeg_xmin_seconds(EEG, fileName) + (segmentInfo.start_sample - 1) / EEGSegment.srate;
        end
        EEGSegment.xmin = originalStartTimeSec;
        EEGSegment.xmax = originalStartTimeSec + (EEGSegment.pnts - 1) / EEGSegment.srate;
        EEGSegment.times = (EEGSegment.xmin + (0:(EEGSegment.pnts-1)) / EEGSegment.srate) * 1000;
    end
    EEGSegment.event = [];
    EEGSegment.urevent = [];
    EEGSegment.epoch = [];
    if isfield(EEGSegment, 'datfile')
        EEGSegment.datfile = '';
    end
    EEGSegment = remove_time_dependent_eeg_fields(EEGSegment);
    EEGSegment = run_eeg_checkset_with_event_repair(EEGSegment, cfg, fileName);
end

function [EEG, loadInfo, loadError] = load_preprocessed_eeg_set(fileName, cfg)
    setPath = fullfile(cfg.inputSetDirectory, fileName);
    EEG = struct();
    loadError = [];
    loadInfo = initialize_load_info(fileName, setPath);

    try
        try
            EEG = pop_loadset('filename', fileName, 'filepath', cfg.inputSetDirectory);
            loadInfo.method = 'pop_loadset';
            loadInfo.direct_mat_fallback_status = 'not_needed_pop_loadset_success';
        catch ME
            loadInfo.pop_loadset_error = ME.message;
            loadInfo.pop_loadset_stack = format_exception_stack(ME.stack);
            if ~isfield(cfg, 'useDirectMatLoadingFallback') || ~cfg.useDirectMatLoadingFallback
                loadInfo.method = 'pop_loadset_failed_no_direct_mat_fallback';
                loadInfo.direct_mat_fallback_status = 'not_attempted_disabled';
                [loadError, loadInfo] = attach_load_error_to_info(ME, loadInfo);
                return;
            end

            loadInfo.method = 'direct_mat_fallback_attempted';
            loadInfo.direct_mat_fallback_attempted = true;
            loadInfo.direct_mat_fallback_status = 'attempted_after_pop_loadset_failure';
            try
                EEG = load_eeg_structure_from_set_matfile(setPath);
                loadInfo.method = 'direct_mat_fallback';
                loadInfo.direct_mat_fallback_status = 'success';
            catch MEfallback
                loadInfo.method = 'direct_mat_fallback_failed';
                loadInfo.direct_mat_fallback_status = 'failed';
                loadInfo.direct_mat_fallback_error = MEfallback.message;
                loadInfo.direct_mat_fallback_stack = format_exception_stack(MEfallback.stack);
                [loadError, loadInfo] = attach_load_error_to_info(MEfallback, loadInfo);
                return;
            end
        end

        [EEG, loadInfo, materializeError] = materialize_external_eeg_data(EEG, setPath, loadInfo);
        if ~isempty(materializeError)
            [loadError, loadInfo] = attach_load_error_to_info(materializeError, loadInfo);
            return;
        end

        [EEG, eventMetadataDiscarded] = prepare_eeg_event_metadata_for_continuous_segmentation(EEG, cfg);
        loadInfo.event_metadata_discarded = eventMetadataDiscarded;

        loadInfo.input_checkset_status = 'attempted';
        try
            validate_minimal_eeg_structure_before_checkset(EEG, cfg, fileName);
            EEG = run_eeg_checkset_with_event_repair(EEG, cfg, fileName);
            loadInfo.input_checkset_status = 'passed';
        catch MEcheck
            loadInfo.input_checkset_status = 'failed';
            loadInfo.input_checkset_error = MEcheck.message;
            loadInfo.input_checkset_stack = format_exception_stack(MEcheck.stack);
            if is_structural_rejection_exception(MEcheck)
                rethrow(MEcheck);
            else
                error('EEGSegmentExtraction:StructuralExclusion', ...
                    '[%s] input eeg_checkset failed during structural normalization after loading/materialization: %s', ...
                    fileName, MEcheck.message);
            end
        end
    catch ME
        [loadError, loadInfo] = attach_load_error_to_info(ME, loadInfo);
    end
end

function loadInfo = initialize_load_info(fileName, setPath)
    if nargin < 1; fileName = ''; end
    if nargin < 2; setPath = ''; end
    loadInfo = struct();
    loadInfo.input_set_file = fileName;
    loadInfo.input_set_path = setPath;
    loadInfo.method = '';
    loadInfo.pop_loadset_error = '';
    loadInfo.pop_loadset_stack = '';
    loadInfo.direct_mat_fallback_attempted = false;
    loadInfo.direct_mat_fallback_status = 'not_attempted';
    loadInfo.direct_mat_fallback_error = '';
    loadInfo.direct_mat_fallback_stack = '';
    loadInfo.input_checkset_status = 'not_attempted';
    loadInfo.input_checkset_error = '';
    loadInfo.input_checkset_stack = '';
    loadInfo.event_metadata_discarded = false;
    loadInfo.external_data_materialization_attempted = false;
    loadInfo.external_data_loaded = false;
    loadInfo.external_data_already_materialized = false;
    loadInfo.external_data_status = 'not_checked';
    loadInfo.external_data_file = '';
    loadInfo.external_data_filename = '';
    loadInfo.external_data_source_field = '';
    loadInfo.external_data_candidate_paths = {};
    loadInfo.external_expected_elements = NaN;
    loadInfo.external_expected_bytes = NaN;
    loadInfo.external_actual_bytes = NaN;
    loadInfo.external_read_values = NaN;
    loadInfo.external_nbchan = NaN;
    loadInfo.external_pnts = NaN;
    loadInfo.external_trials = NaN;
    loadInfo.external_data_precision = 'float32';
    loadInfo.external_byte_order = 'ieee-le';
    loadInfo.external_data_read_method = '';
    loadInfo.external_byte_size_validated = false;
    loadInfo.external_element_count_validated = false;
    loadInfo.external_data_size = '';
    loadInfo.external_data_message = '';
    loadInfo.load_error_identifier = '';
    loadInfo.load_error_message = '';
    loadInfo.load_error_stack = '';
end

function [loadError, loadInfo] = attach_load_error_to_info(ME, loadInfo)
    loadError = ME;
    loadInfo.load_error_identifier = ME.identifier;
    loadInfo.load_error_message = ME.message;
    loadInfo.load_error_stack = format_exception_stack(ME.stack);
end

function result = populate_result_from_load_info(result, loadInfo)
    if nargin < 2 || isempty(loadInfo) || ~isstruct(loadInfo)
        return;
    end
    result.loadMethod = get_struct_field_or_default(loadInfo, 'method', '');
    popLoadError = char(string(get_struct_field_or_default(loadInfo, 'pop_loadset_error', '')));
    directMatError = char(string(get_struct_field_or_default(loadInfo, 'direct_mat_fallback_error', '')));
    inputChecksetError = char(string(get_struct_field_or_default(loadInfo, 'input_checkset_error', '')));
    fallbackReasonParts = {};
    if ~isempty(popLoadError)
        fallbackReasonParts{end+1} = ['pop_loadset failed: ' popLoadError];
    end
    if ~isempty(directMatError)
        fallbackReasonParts{end+1} = ['direct_mat_fallback failed: ' directMatError];
    end
    if ~isempty(inputChecksetError)
        fallbackReasonParts{end+1} = ['input eeg_checkset failed: ' inputChecksetError];
    end
    result.loadFallbackReason = strjoin(fallbackReasonParts, ' | ');
    result.directMatFallbackAttempted = logical(get_struct_field_or_default(loadInfo, 'direct_mat_fallback_attempted', false));
    result.directMatFallbackStatus = char(string(get_struct_field_or_default(loadInfo, 'direct_mat_fallback_status', '')));
    result.directMatFallbackError = directMatError;
    result.inputChecksetStatus = char(string(get_struct_field_or_default(loadInfo, 'input_checkset_status', '')));
    result.inputChecksetError = inputChecksetError;
    result.eventMetadataDiscarded = logical(get_struct_field_or_default(loadInfo, 'event_metadata_discarded', false));
    result.externalDataMaterializationAttempted = logical(get_struct_field_or_default(loadInfo, 'external_data_materialization_attempted', false));
    result.externalDataLoaded = logical(get_struct_field_or_default(loadInfo, 'external_data_loaded', false));
    result.externalDataAlreadyMaterialized = logical(get_struct_field_or_default(loadInfo, 'external_data_already_materialized', false));
    result.externalDataStatus = char(string(get_struct_field_or_default(loadInfo, 'external_data_status', '')));
    result.externalDataFile = char(string(get_struct_field_or_default(loadInfo, 'external_data_file', '')));
    result.externalDataFileName = char(string(get_struct_field_or_default(loadInfo, 'external_data_filename', '')));
    result.externalDataSourceField = char(string(get_struct_field_or_default(loadInfo, 'external_data_source_field', '')));
    result.externalDataCandidatePaths = join_text_values(get_struct_field_or_default(loadInfo, 'external_data_candidate_paths', {}), '; ');
    result.externalExpectedElements = double(get_struct_field_or_default(loadInfo, 'external_expected_elements', NaN));
    result.externalExpectedBytes = double(get_struct_field_or_default(loadInfo, 'external_expected_bytes', NaN));
    result.externalActualBytes = double(get_struct_field_or_default(loadInfo, 'external_actual_bytes', NaN));
    result.externalReadValues = double(get_struct_field_or_default(loadInfo, 'external_read_values', NaN));
    result.externalNbchan = double(get_struct_field_or_default(loadInfo, 'external_nbchan', NaN));
    result.externalPnts = double(get_struct_field_or_default(loadInfo, 'external_pnts', NaN));
    result.externalTrials = double(get_struct_field_or_default(loadInfo, 'external_trials', NaN));
    result.externalDataPrecision = char(string(get_struct_field_or_default(loadInfo, 'external_data_precision', '')));
    result.externalByteOrder = char(string(get_struct_field_or_default(loadInfo, 'external_byte_order', '')));
    result.externalByteSizeValidated = logical(get_struct_field_or_default(loadInfo, 'external_byte_size_validated', false));
    result.externalElementCountValidated = logical(get_struct_field_or_default(loadInfo, 'external_element_count_validated', false));
    result.externalDataSize = char(string(get_struct_field_or_default(loadInfo, 'external_data_size', '')));
    result.externalDataMessage = char(string(get_struct_field_or_default(loadInfo, 'external_data_message', '')));
    if isempty(result.externalDataMessage)
        result.externalDataMessage = char(string(get_struct_field_or_default(loadInfo, 'load_error_message', '')));
    end
end

function value = get_struct_field_or_default(S, fieldName, defaultValue)
    value = defaultValue;
    if isstruct(S) && isfield(S, fieldName) && ~isempty(S.(fieldName))
        value = S.(fieldName);
    end
end

function audit = create_load_audit_info(loadInfo)
    if nargin < 1 || isempty(loadInfo) || ~isstruct(loadInfo)
        audit = struct();
        return;
    end
    audit = loadInfo;
    if isfield(audit, 'pop_loadset_stack') && isempty(audit.pop_loadset_stack)
        audit = rmfield(audit, 'pop_loadset_stack');
    end
    if isfield(audit, 'direct_mat_fallback_stack') && isempty(audit.direct_mat_fallback_stack)
        audit = rmfield(audit, 'direct_mat_fallback_stack');
    end
    if isfield(audit, 'input_checkset_stack') && isempty(audit.input_checkset_stack)
        audit = rmfield(audit, 'input_checkset_stack');
    end
    if isfield(audit, 'load_error_stack') && isempty(audit.load_error_stack)
        audit = rmfield(audit, 'load_error_stack');
    end
end

function EEG = load_eeg_structure_from_set_matfile(setPath)
    if exist(setPath, 'file') ~= 2
        error('EEGSegmentExtraction:StructuralExclusion', ...
            'Input .set file does not exist: %s', setPath);
    end

    try
        S = load(setPath, '-mat');
    catch ME
        error('EEGSegmentExtraction:StructuralExclusion', ...
            'Direct MAT loading failed for %s: %s', setPath, ME.message);
    end

    if isfield(S, 'EEG')
        EEG = S.EEG;
        return;
    end

    if isfield(S, 'data') && isfield(S, 'srate') && isfield(S, 'nbchan')
        EEG = S;
        return;
    end

    fields = fieldnames(S);
    for i = 1:numel(fields)
        candidate = S.(fields{i});
        if isstruct(candidate) && isfield(candidate, 'data') && isfield(candidate, 'srate') && isfield(candidate, 'nbchan')
            EEG = candidate;
            return;
        end
    end

    error('EEGSegmentExtraction:StructuralExclusion', ...
        'No EEGLAB EEG structure was found in the .set file: %s', setPath);
end

function [EEG, loadInfo, materializeError] = materialize_external_eeg_data(EEG, setPath, loadInfo)
    materializeError = [];
    try
        loadInfo.external_data_precision = 'float32';
        loadInfo.external_byte_order = 'ieee-le';
        if isfield(EEG, 'data') && isnumeric(EEG.data) && ~isempty(EEG.data)
            loadInfo.external_data_materialization_attempted = false;
            loadInfo.external_data_loaded = false;
            loadInfo.external_data_already_materialized = true;
            loadInfo.external_data_status = 'already_materialized_numeric_nonempty';
            loadInfo.external_data_read_method = 'not_applicable_already_materialized_numeric_data';
            loadInfo.external_data_message = 'EEG.data was already a nonempty numeric array; no external .fdt materialization was needed.';
            return;
        end

        loadInfo.external_data_materialization_attempted = true;
        loadInfo.external_data_loaded = false;
        loadInfo.external_data_already_materialized = false;
        loadInfo.external_data_status = 'attempted';
        loadInfo.external_data_read_method = 'not_started';

        dataFileName = '';
        if isfield(EEG, 'data')
            [candidateName, candidateReadable] = extract_nonempty_text_scalar(EEG.data);
            if candidateReadable
                dataFileName = candidateName;
                loadInfo.external_data_source_field = 'EEG.data';
            end
        end
        if isempty(dataFileName) && isfield(EEG, 'datfile')
            [candidateName, candidateReadable] = extract_nonempty_text_scalar(EEG.datfile);
            if candidateReadable
                dataFileName = candidateName;
                loadInfo.external_data_source_field = 'EEG.datfile';
            end
        end
        loadInfo.external_data_filename = dataFileName;

        if isempty(dataFileName)
            error('EEGSegmentExtraction:StructuralExclusion', ...
                ['EEG.data is not materialized and no readable scalar external data filename is specified in ' ...
                 'EEG.data or EEG.datfile. Non-scalar cell/string filename fields are not accepted.']);
        end

        if isempty(regexpi(dataFileName, '^[a-z0-9_][a-z0-9_. -]*[.]fdt$', 'once'))
            error('EEGSegmentExtraction:StructuralExclusion', 'Use a local .fdt basename alongside the .set file.');
        end
        candidatePaths = {fullfile(fileparts(setPath), dataFileName)};
        loadInfo.external_data_candidate_paths = candidatePaths;

        dataPath = '';
        for i = 1:numel(candidatePaths)
            if exist(candidatePaths{i}, 'file') == 2
                dataPath = candidatePaths{i};
                break;
            end
        end
        loadInfo.external_data_file = dataPath;
        if isempty(dataPath)
            error('EEGSegmentExtraction:StructuralExclusion', ...
                'External EEGLAB data file was not found: %s. Candidate paths checked: %s', ...
                dataFileName, join_text_values(candidatePaths, ' | '));
        end

        nbchan = require_positive_integer_scalar_field(EEG, 'nbchan', setPath, ...
            '; external data cannot be materialized.');
        loadInfo.external_nbchan = nbchan;
        pnts = require_positive_integer_scalar_field(EEG, 'pnts', setPath, ...
            '; external data cannot be materialized.');
        loadInfo.external_pnts = pnts;
        nTrials = require_positive_integer_scalar_field(EEG, 'trials', setPath, ...
            '; external data cannot be materialized.');
        loadInfo.external_trials = nTrials;

        expectedElements = nbchan * pnts * nTrials;
        loadInfo.external_expected_elements = expectedElements;
        if ~isfinite(expectedElements) || expectedElements <= 0 || expectedElements ~= floor(expectedElements)
            error('EEGSegmentExtraction:StructuralExclusion', ...
                'External data expected element count is invalid: nbchan=%g, pnts=%g, trials=%g.', ...
                nbchan, pnts, nTrials);
        end
        if expectedElements > flintmax('double') / 4
            error('EEGSegmentExtraction:StructuralExclusion', ...
                'External data expected element count %.0f is too large for exact float32 byte-size validation.', ...
                expectedElements);
        end

        dataFileInfo = dir(dataPath);
        if isempty(dataFileInfo)
            error('EEGSegmentExtraction:StructuralExclusion', ...
                'External EEGLAB data file could not be inspected: %s', dataPath);
        end
        actualBytes = double(dataFileInfo(1).bytes);
        expectedBytes = expectedElements * 4;
        loadInfo.external_actual_bytes = actualBytes;
        loadInfo.external_expected_bytes = expectedBytes;
        if actualBytes ~= expectedBytes
            error('EEGSegmentExtraction:StructuralExclusion', ...
                ['External data file size is %.0f bytes; expected %.0f bytes for %.0f float32 values ' ...
                 'with [nbchan pnts trials]=[%.0f %.0f %.0f].'], ...
                actualBytes, expectedBytes, expectedElements, nbchan, pnts, nTrials);
        end
        loadInfo.external_byte_size_validated = true;

        try
            loadInfo.external_data_read_method = 'fopen_fread_float32_explicit_machinefmt';
            fid = fopen(dataPath, 'rb', loadInfo.external_byte_order);
            if fid == -1
                error('Could not open external data file: %s', dataPath);
            end
            cleanupObj = onCleanup(@() fclose(fid));
            [data, readCount] = fread(fid, expectedElements, 'float32=>double');
            loadInfo.external_read_values = double(readCount);
        catch ME
            error('EEGSegmentExtraction:StructuralExclusion', ...
                'Could not load external EEGLAB data file %s as %s %s: %s', ...
                dataPath, loadInfo.external_byte_order, loadInfo.external_data_precision, ME.message);
        end

        if ~isnumeric(data) || isempty(data)
            error('EEGSegmentExtraction:StructuralExclusion', ...
                'External data file %s did not yield a numeric nonempty data array.', dataPath);
        end
        if numel(data) ~= expectedElements
            error('EEGSegmentExtraction:StructuralExclusion', ...
                'External data file contains %d readable values; expected %.0f.', numel(data), expectedElements);
        end
        if loadInfo.external_read_values ~= expectedElements
            error('EEGSegmentExtraction:StructuralExclusion', ...
                'External data fread returned %.0f values; expected %.0f.', ...
                loadInfo.external_read_values, expectedElements);
        end
        loadInfo.external_element_count_validated = true;

        data = reshape(double(data), [nbchan, pnts * nTrials]);
        if nTrials > 1
            data = reshape(data, [nbchan, pnts, nTrials]);
        end

        expectedSize = [nbchan, pnts];
        if nTrials > 1
            expectedSize = [expectedSize, nTrials];
        end
        loadInfo.external_data_size = mat2str(size(data));
        if ~isequal(size(data), expectedSize)
            error('EEGSegmentExtraction:StructuralExclusion', ...
                'Materialized external data size %s is inconsistent with expected size %s.', ...
                mat2str(size(data)), mat2str(expectedSize));
        end

        EEG.data = data;
        loadInfo.external_data_loaded = true;
        loadInfo.external_data_file = dataPath;
        loadInfo.external_data_status = 'loaded_float32_ieee_le_exact_byte_size_verified';
        loadInfo.external_data_message = 'External .fdt was materialized with explicit ieee-le float32 fread after exact byte-size and element-count validation.';
    catch ME
        materializeError = ME;
        loadInfo.external_data_loaded = false;
        if ~isfield(loadInfo, 'external_data_status') || isempty(loadInfo.external_data_status)
            loadInfo.external_data_status = 'failed';
        elseif ~startsWith(loadInfo.external_data_status, 'failed')
            loadInfo.external_data_status = ['failed_after_' char(string(loadInfo.external_data_status))];
        end
        loadInfo.external_data_message = ME.message;
    end
end

function [txt, ok] = extract_nonempty_text_scalar(value)
    txt = '';
    ok = false;
    if isempty(value)
        return;
    end

    if iscell(value)
        if numel(value) ~= 1 || isempty(value{1})
            return;
        end
        value = value{1};
    end

    if isstring(value)
        if ~isscalar(value) || any(ismissing(value), 'all')
            return;
        end
        txt = strtrim(char(value));
        ok = ~isempty(txt);
        return;
    end

    if ischar(value)
        if ~isvector(value)
            return;
        end
        txt = strtrim(char(value(:).'));
        ok = ~isempty(txt);
        return;
    end
end

function [EEG, discarded] = prepare_eeg_event_metadata_for_continuous_segmentation(EEG, cfg)
    discarded = false;
    if isfield(cfg, 'discardEventMetadata') && cfg.discardEventMetadata
        if (isfield(EEG, 'event') && ~isempty(EEG.event)) || ...
           (isfield(EEG, 'urevent') && ~isempty(EEG.urevent)) || ...
           (isfield(EEG, 'epoch') && ~isempty(EEG.epoch))
            discarded = true;
        end
        EEG.event = [];
        EEG.urevent = [];
        EEG.epoch = [];
        return;
    end

    if isfield(EEG, 'event') && isfield(EEG, 'urevent') && isstruct(EEG.event) && isstruct(EEG.urevent)
        [EEG.event, EEG.urevent] = harmonize_struct_field_sets(EEG.event, EEG.urevent);
    end
end

function [A, B] = harmonize_struct_field_sets(A, B)
    if isempty(A) || isempty(B) || ~isstruct(A) || ~isstruct(B)
        return;
    end
    fieldSet = unique([fieldnames(A); fieldnames(B)], 'stable');
    A = add_missing_struct_fields(A, fieldSet);
    B = add_missing_struct_fields(B, fieldSet);
end

function S = add_missing_struct_fields(S, fieldSet)
    for i = 1:numel(fieldSet)
        if ~isfield(S, fieldSet{i})
            [S.(fieldSet{i})] = deal([]);
        end
    end
    S = orderfields(S, fieldSet);
end

function validate_minimal_eeg_structure_before_checkset(EEG, cfg, fileName)
    if nargin < 3 || isempty(fileName)
        fileName = '<unknown>';
    end
    if ~isstruct(EEG)
        error('EEGSegmentExtraction:StructuralExclusion', ...
            '[%s] Loaded object is not an EEGLAB EEG structure.', fileName);
    end
    if ~isfield(EEG, 'data') || isempty(EEG.data)
        error('EEGSegmentExtraction:StructuralExclusion', '[%s] EEG.data is missing or empty before eeg_checkset.', fileName);
    end
    if ~isnumeric(EEG.data) || ~isreal(EEG.data)
        error('EEGSegmentExtraction:StructuralExclusion', '[%s] EEG.data must be a real numeric array before eeg_checkset.', fileName);
    end
    if isfield(cfg, 'requireContinuousData') && cfg.requireContinuousData && ~ismatrix(EEG.data)
        error('EEGSegmentExtraction:StructuralExclusion', '[%s] EEG.data must be continuous 2-D data before eeg_checkset.', fileName);
    end
    if ~isfield(EEG, 'srate') || ~(isnumeric(EEG.srate) || islogical(EEG.srate)) || ...
            ~isscalar(EEG.srate) || ~isfinite(double(EEG.srate)) || double(EEG.srate) <= 0
        error('EEGSegmentExtraction:StructuralExclusion', '[%s] EEG.srate is missing or invalid before eeg_checkset.', fileName);
    end

    nbchan = require_positive_integer_scalar_field(EEG, 'nbchan', fileName, ' before eeg_checkset.');
    pnts = require_positive_integer_scalar_field(EEG, 'pnts', fileName, ' before eeg_checkset.');
    if size(EEG.data, 1) ~= nbchan
        error('EEGSegmentExtraction:StructuralExclusion', ...
            '[%s] EEG.nbchan=%.0f is inconsistent with size(EEG.data,1)=%.0f before eeg_checkset.', ...
            fileName, nbchan, size(EEG.data, 1));
    end
    if size(EEG.data, 2) ~= pnts
        error('EEGSegmentExtraction:StructuralExclusion', ...
            '[%s] EEG.pnts=%.0f is inconsistent with size(EEG.data,2)=%.0f before eeg_checkset.', ...
            fileName, pnts, size(EEG.data, 2));
    end

    if isfield(cfg, 'requireContinuousData') && cfg.requireContinuousData
        trials = require_positive_integer_scalar_field(EEG, 'trials', fileName, ' before eeg_checkset.');
        if trials ~= 1
            error('EEGSegmentExtraction:StructuralExclusion', ...
                '[%s] EEG.trials must be equal to 1 before eeg_checkset for continuous resting-state data; found %.0f.', ...
                fileName, trials);
        end
    end

    if ~isfield(EEG, 'chanlocs') || numel(EEG.chanlocs) ~= nbchan || ~isfield(EEG.chanlocs, 'labels')
        error('EEGSegmentExtraction:StructuralExclusion', ...
            '[%s] EEG.chanlocs.labels are missing or inconsistent with EEG.nbchan before eeg_checkset.', fileName);
    end
end

function EEG = run_eeg_checkset_with_event_repair(EEG, cfg, fileName)
    try
        EEG = eeg_checkset(EEG);
    catch ME
        isStructAssignmentFailure = strcmp(ME.identifier, 'MATLAB:heterogeneousStrucAssignment') || ...
            contains(lower(ME.message), lower('Subscripted assignment between dissimilar structures'));
        if isStructAssignmentFailure
            EEG.event = [];
            EEG.urevent = [];
            EEG.epoch = [];
            try
                EEG = eeg_checkset(EEG);
                warning('EEGSegmentExtraction:EventMetadataDiscardedForCheckset', ...
                    '[%s] Event metadata were discarded to resolve an EEGLAB structure-field inconsistency.', fileName);
                return;
            catch ME2
                error('eeg_checkset failed after event-metadata repair for %s: %s', fileName, ME2.message);
            end
        end
        if isfield(cfg, 'discardEventMetadata') && cfg.discardEventMetadata
            error('eeg_checkset failed for %s after event metadata had been discarded: %s', fileName, ME.message);
        else
            error('eeg_checkset failed for %s: %s', fileName, ME.message);
        end
    end
end

function EEG = remove_time_dependent_eeg_fields(EEG)
    fieldsToClear = {'icaact','specdata','specicaact'};
    for i = 1:numel(fieldsToClear)
        if isfield(EEG, fieldsToClear{i})
            EEG.(fieldsToClear{i}) = [];
        end
    end
end

function EEGSegment = append_segment_extraction_metadata(EEGSegment, cfg, originalFileName, segmentInfo)
    if ~isfield(EEGSegment, 'etc') || isempty(EEGSegment.etc)
        EEGSegment.etc = struct();
    end

    cfgStored = cfg;
    if isfield(cfgStored, 'inputSetDirectory')
        cfgStored.inputSetDirectory = char(cfgStored.inputSetDirectory);
    end
    if isfield(cfgStored, 'outputSetDirectory')
        cfgStored.outputSetDirectory = char(cfgStored.outputSetDirectory);
    end

    metadataField = get_segment_metadata_field_name(cfgStored);
    segmentMetadata = struct();
    segmentMetadata.original_file = originalFileName;
    segmentMetadata.created_on = char(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));
    segmentMetadata.segment_info = segmentInfo;
    segmentMetadata.parameters = cfgStored;
    segmentMetadata.output_naming = struct( ...
        'output_suffix', cfgStored.outputSuffix, ...
        'log_pattern', 'seg90qc_log_yyyymmdd_HHMMSS.txt', ...
        'summary_pattern', 'seg90qc_summary_yyyymmdd_HHMMSS.mat/csv/xlsx');
    if isfield(cfgStored, 'provenance')
        segmentMetadata.provenance = cfgStored.provenance;
    else
        segmentMetadata.provenance = collect_segment_extraction_provenance(cfgStored);
    end
    segmentMetadata.method = ['Rank 90-s windows by amplitude, variance, kurtosis, spectral slope, and gradient. ' ...
        'Review the QC tier of the selected window before downstream analysis.'];

    EEGSegment.etc.(metadataField) = segmentMetadata;
    if isfield(cfgStored, 'writeLegacyMetadataAlias') && cfgStored.writeLegacyMetadataAlias && ...
            isfield(cfgStored, 'legacyMetadataFieldName') && isvarname(cfgStored.legacyMetadataFieldName) && ...
            ~strcmp(metadataField, cfgStored.legacyMetadataFieldName)
        EEGSegment.etc.(cfgStored.legacyMetadataFieldName) = segmentMetadata;
    end
end

% Ranks 1-s-stepped 90-s candidates by composite QC metrics and assigns qc_accepted or qc_flagged strata.
function [selectedSegmentData, segmentInfo] = identify_seg90qc_segment(EEG, cfg, fileName)
    data = double(EEG.data);
    srate = double(EEG.srate);
    segSamp = round(cfg.segmentLengthSec * srate);
    stepSamp = max(1, round(cfg.candidateStepSec * srate));

    selectedSegmentData = [];
    segmentInfo = [];

    verbose = isfield(cfg, 'qcLog') && isfield(cfg.qcLog, 'enable') && cfg.qcLog.enable;
    printPrescreen = verbose && isfield(cfg.qcLog, 'printPrescreen') && cfg.qcLog.printPrescreen;
    printFullQC = verbose && isfield(cfg.qcLog, 'printFullQC') && cfg.qcLog.printFullQC;
    maxExamples = 5;
    if isfield(cfg, 'qcLog') && isfield(cfg.qcLog, 'maxExamples')
        maxExamples = cfg.qcLog.maxExamples;
    end

    if size(data, 2) < segSamp
        if verbose
            fprintf('[QC][%s] Data are shorter than the required segment length: %.2f s < %.2f s.%s', ...
                fileName, size(data,2)/srate, cfg.segmentLengthSec, newline);
        end
        return;
    end

    starts = 1:stepSamp:(size(data,2) - segSamp + 1);
    finalStart = size(data,2) - segSamp + 1;
    if ~isempty(starts) && starts(end) ~= finalStart
        starts = [starts finalStart];
    end
    nCandidates = numel(starts);
    if nCandidates == 0
        if verbose
            fprintf('[QC][%s] No available 90-s candidate segments.%s', fileName, newline);
        end
        return;
    end

    preScores = nan(nCandidates, 1);
    preInfos(nCandidates) = struct('amp_fail', false, 'amp_peak', NaN, ...
        'amp_pass_ratio', NaN, 'amp_q_max', NaN, ...
        'grad_pass_ratio_fast', NaN, 'kurt_pass_ratio_fast', NaN, ...
        'nonflat_channel_ratio_fast', NaN, 'near_flat_channel_count_fast', NaN, ...
        'start_sec', NaN);

    for iCand = 1:nCandidates
        idx = starts(iCand):(starts(iCand) + segSamp - 1);
        seg = data(:, idx);
        [preScores(iCand), preInfo] = compute_prescreen_quality_score(seg, cfg, srate);
        preInfos(iCand).amp_fail = preInfo.amp_fail;
        preInfos(iCand).amp_peak = preInfo.amp_peak;
        preInfos(iCand).amp_pass_ratio = preInfo.amp_pass_ratio;
        preInfos(iCand).amp_q_max = preInfo.amp_q_max;
        preInfos(iCand).grad_pass_ratio_fast = preInfo.grad_pass_ratio_fast;
        preInfos(iCand).kurt_pass_ratio_fast = preInfo.kurt_pass_ratio_fast;
        preInfos(iCand).nonflat_channel_ratio_fast = preInfo.nonflat_channel_ratio_fast;
        preInfos(iCand).near_flat_channel_count_fast = preInfo.near_flat_channel_count_fast;
        preInfos(iCand).start_sec = (idx(1)-1)/srate;
    end

    prescreenFlagCount = sum([preInfos.amp_fail]);
    if printPrescreen
        fprintf('[QC][%s] Absolute-amplitude-quantile prescreen flagged %d/%d candidates ', ...
            fileName, prescreenFlagCount, nCandidates);
        if cfg.quality.prescreenActsAsHardGate
            fprintf('(abs_thr=%g uV, q=%.1f%%, ch_pass<%.2f). Prescreen-flagged candidates are excluded from full scoring.%s', ...
                cfg.absoluteAmplitudeQuantileThresholdMicrovolt, cfg.quality.prescreenAmplitudeQuantile, ...
                cfg.quality.prescreenAmplitudePassRatio, newline);
        else
            fprintf('(abs_thr=%g uV, q=%.1f%%, ch_pass<%.2f). All candidates remain eligible for full scoring.%s', ...
                cfg.absoluteAmplitudeQuantileThresholdMicrovolt, cfg.quality.prescreenAmplitudeQuantile, ...
                cfg.quality.prescreenAmplitudePassRatio, newline);
        end
        if prescreenFlagCount > 0
            exIdx = find([preInfos.amp_fail], min(maxExamples, prescreenFlagCount), 'first');
            for kk = exIdx
                fprintf('  - Prescreen flag @%.1f s: ch_pass=%.2f, max_q=%.2f uV%s', ...
                    preInfos(kk).start_sec, preInfos(kk).amp_pass_ratio, ...
                    preInfos(kk).amp_q_max, newline);
            end
        end
    end

    if cfg.quality.prescreenActsAsHardGate
        fullCandidateIdx = find(isfinite(preScores));
    else
        fullCandidateIdx = 1:nCandidates;
    end
    if printFullQC
        fprintf('[QC][%s] Full QC scores candidate segments: %d/%d.%s', ...
            fileName, numel(fullCandidateIdx), nCandidates, newline);
    end

    failCount = struct('amplitude',0, 'variance',0, 'kurtosis',0, 'spectral',0, 'gradient',0);
    nFullPass = 0;
    selectionPolicy = char(string(cfg.selectionPolicy));

    if isempty(fullCandidateIdx)
        if verbose
            if cfg.quality.prescreenActsAsHardGate
                fprintf('[QC][%s] All candidate segments failed the prescreen hard gate; no full-QC candidate will be saved.%s', ...
                    fileName, newline);
            else
                fprintf('[QC][%s] No full-QC candidate index was available.%s', fileName, newline);
            end
        end
        segmentInfo = struct();
        segmentInfo.no_output = true;
        segmentInfo.selection_policy = selectionPolicy;
        segmentInfo.selection_rule = ['prescreen hard-gate QC policy; no candidate passed the amplitude-quantile ' ...
            'prescreen, so no full-QC candidate was evaluated or saved'];
        segmentInfo.selection_status = 'qc_policy_no_output';
        segmentInfo.qc_tier = 'qc_policy_no_output';
        if cfg.quality.prescreenActsAsHardGate
            segmentInfo.rejection_reason = sprintf(['All %d candidate segment(s) failed the prescreen hard gate ' ...
                '(abs_thr=%g uV, q=%.1f%%, required_ch_pass=%.2f); no output was saved under the active QC policy.'], ...
                nCandidates, cfg.absoluteAmplitudeQuantileThresholdMicrovolt, ...
                cfg.quality.prescreenAmplitudeQuantile, cfg.quality.prescreenAmplitudePassRatio);
        else
            segmentInfo.rejection_reason = 'No full-QC candidate index was available despite prescreen hard gate being disabled.';
        end
        segmentInfo.prescreen_hard_gate_all_failed = logical(cfg.quality.prescreenActsAsHardGate);
        segmentInfo.num_candidates_total = nCandidates;
        segmentInfo.num_candidates_prescreen_passed = nCandidates - prescreenFlagCount;
        segmentInfo.num_candidates_prescreen_flagged = prescreenFlagCount;
        segmentInfo.num_candidates_fullqc_evaluated = 0;
        segmentInfo.num_candidates_fullqc_passed = 0;
        segmentInfo.fail_count = failCount;
        return;
    end

    highestAcceptedScore = -inf;
    highestAcceptedCandidateIdx = NaN;
    highestAcceptedQuality = [];
    highestAcceptedPrescreenScore = NaN;

    highestFlaggedScore = -inf;
    highestFlaggedCandidateIdx = NaN;
    highestFlaggedQuality = [];
    highestFlaggedPrescreenScore = NaN;

    nPrintedAccepted = 0;
    nPrintedFlagged = 0;

    for j = 1:numel(fullCandidateIdx)
        iCand = fullCandidateIdx(j);
        idx = starts(iCand):(starts(iCand) + segSamp - 1);
        seg = data(:, idx);
        q = quantify_segment_quality(seg, cfg, srate);
        segStartSec = (idx(1)-1)/srate;
        segEndSec = (idx(end)-1)/srate;

        if q.is_accepted
            nFullPass = nFullPass + 1;
            if printFullQC && nPrintedAccepted < maxExamples
                fprintf(['[QC][%s] ACCEPT FullQC-%d/%d @%.2f-%.2f s | score=%.4f | ' ...
                    'amp=%.2f | var=%.2f | kurt=%.2f | spec=%.2f | grad=%.2f%s'], ...
                    fileName, j, numel(fullCandidateIdx), segStartSec, segEndSec, ...
                    q.raw_composite_score, q.amplitude_pass_ratio, q.variance_within, ...
                    q.kurtosis_pass_ratio, q.spectral_pass_ratio, q.gradient_pass_ratio, newline);
                nPrintedAccepted = nPrintedAccepted + 1;
            end
            if q.raw_composite_score > highestAcceptedScore
                highestAcceptedScore = q.raw_composite_score;
                highestAcceptedCandidateIdx = iCand;
                highestAcceptedQuality = q;
                highestAcceptedPrescreenScore = preScores(iCand);
            end
        else
            failCount.amplitude = failCount.amplitude + double(~q.amplitude_ok);
            failCount.variance  = failCount.variance  + double(~q.variance_ok);
            failCount.kurtosis  = failCount.kurtosis  + double(~q.kurtosis_ok);
            failCount.spectral  = failCount.spectral  + double(~q.spectral_ok);
            failCount.gradient  = failCount.gradient  + double(~q.gradient_ok);

            if q.raw_composite_score > highestFlaggedScore
                highestFlaggedScore = q.raw_composite_score;
                highestFlaggedCandidateIdx = iCand;
                highestFlaggedQuality = q;
                highestFlaggedPrescreenScore = preScores(iCand);
            end

            if printFullQC && nPrintedFlagged < maxExamples
                reasons = format_quality_rejection_reasons(q, cfg);
                fprintf('[QC][%s] FLAG FullQC-%d/%d @%.2f-%.2f s | score=%.4f | %s%s', ...
                    fileName, j, numel(fullCandidateIdx), segStartSec, segEndSec, ...
                    q.raw_composite_score, strjoin(reasons, '; '), newline);
                nPrintedFlagged = nPrintedFlagged + 1;
            end
        end
    end

    hasAcceptedCandidate = ~isnan(highestAcceptedCandidateIdx);
    hasFlaggedCandidate = ~isnan(highestFlaggedCandidateIdx);

    switch selectionPolicy
        case 'maximum_raw_score_with_qc_tiers'
            if cfg.saveHighestScoringFlaggedSegment
                chooseAccepted = hasAcceptedCandidate && (~hasFlaggedCandidate || highestAcceptedScore >= highestFlaggedScore);
                chooseFlagged = hasFlaggedCandidate && ~chooseAccepted;
                selectionRule = 'maximum continuous raw quality score among all full-QC-evaluated candidates; selected QC tier is reported after selection';
            else
                chooseAccepted = hasAcceptedCandidate;
                chooseFlagged = false;
                selectionRule = 'maximum full-QC-accepted raw quality score; QC-flagged saving disabled by cfg.saveHighestScoringFlaggedSegment=false';
            end
        case 'maximum_accepted_score_only'
            chooseAccepted = hasAcceptedCandidate;
            chooseFlagged = false;
            selectionRule = 'maximum full-QC-accepted raw quality score only; QC-flagged candidates are not saved under cfg.selectionPolicy';
        otherwise
            error('EEGSegmentExtraction:InvalidSelectionPolicy', 'Unsupported cfg.selectionPolicy: %s.', selectionPolicy);
    end

    if chooseAccepted
        selectedIdx = highestAcceptedCandidateIdx;
        selectedQ = highestAcceptedQuality;
        selectedScore = highestAcceptedScore;
        selectedPrescreenScore = highestAcceptedPrescreenScore;
        selectionStatus = 'qc_accepted';
        qcTier = 'qc_accepted';
        passedAllFullQC = true;
        flagSummary = '';
    elseif chooseFlagged
        selectedIdx = highestFlaggedCandidateIdx;
        selectedQ = highestFlaggedQuality;
        selectedScore = highestFlaggedScore;
        selectedPrescreenScore = highestFlaggedPrescreenScore;
        selectionStatus = 'qc_flagged';
        qcTier = 'qc_flagged';
        passedAllFullQC = false;
        flagSummary = strjoin(format_quality_rejection_reasons(selectedQ, cfg), '; ');
        if verbose
            fprintf('[QC][%s] Highest-scoring segment is saved as qc_flagged.%s', fileName, newline);
            fprintf('  Failure counts: AMP=%d, VAR=%d, KURT=%d, SPEC=%d, GRAD=%d%s', ...
                failCount.amplitude, failCount.variance, failCount.kurtosis, ...
                failCount.spectral, failCount.gradient, newline);
        end
    else
        if verbose
            if hasFlaggedCandidate && (~cfg.saveHighestScoringFlaggedSegment || strcmp(selectionPolicy, 'maximum_accepted_score_only'))
                fprintf('[QC][%s] Only QC-flagged candidates were available and the active selection policy does not save them.%s', fileName, newline);
            else
                fprintf('[QC][%s] No structurally valid 90-s candidate could be scored.%s', fileName, newline);
            end
        end
        if hasFlaggedCandidate && (~cfg.saveHighestScoringFlaggedSegment || strcmp(selectionPolicy, 'maximum_accepted_score_only'))
            segmentInfo = struct();
            segmentInfo.no_output = true;
            segmentInfo.selection_policy = selectionPolicy;
            segmentInfo.selection_rule = selectionRule;
            segmentInfo.selection_status = 'qc_policy_no_output';
            segmentInfo.qc_tier = 'qc_policy_no_output';
            if strcmp(selectionPolicy, 'maximum_accepted_score_only')
                segmentInfo.rejection_reason = 'Only QC-flagged 90-s candidates were available and cfg.selectionPolicy=maximum_accepted_score_only.';
            else
                segmentInfo.rejection_reason = 'Only QC-flagged 90-s candidates were available and cfg.saveHighestScoringFlaggedSegment=false.';
            end
            segmentInfo.num_candidates_total = nCandidates;
            segmentInfo.num_candidates_prescreen_passed = nCandidates - prescreenFlagCount;
            segmentInfo.num_candidates_prescreen_flagged = prescreenFlagCount;
            segmentInfo.num_candidates_fullqc_evaluated = numel(fullCandidateIdx);
            segmentInfo.num_candidates_fullqc_passed = nFullPass;
            segmentInfo.fail_count = failCount;
        end
        return;
    end

    selectedSamples = starts(selectedIdx):(starts(selectedIdx) + segSamp - 1);
    selectedSegmentData = data(:, selectedSamples);

    [inputXminSec, inputXminAvailable, inputXminInferredZero] = get_eeg_xmin_seconds(EEG, fileName);
    startTimeFromFirstSampleSec = (selectedSamples(1)-1)/srate;
    endTimeLastSampleFromFirstSampleSec = (selectedSamples(end)-1)/srate;
    endTimeExclusiveFromFirstSampleSec = selectedSamples(end) / srate;

    segmentInfo = struct();
    segmentInfo.start_sample = selectedSamples(1);
    segmentInfo.end_sample = selectedSamples(end);
    segmentInfo.input_xmin_sec = inputXminSec;
    segmentInfo.input_xmin_sec_available = logical(inputXminAvailable);
    segmentInfo.input_xmin_sec_inferred_zero = logical(inputXminInferredZero);
    segmentInfo.start_time_sec_from_first_sample = startTimeFromFirstSampleSec;
    segmentInfo.end_time_sec_last_sample_from_first_sample = endTimeLastSampleFromFirstSampleSec;
    segmentInfo.end_time_sec_exclusive_from_first_sample = endTimeExclusiveFromFirstSampleSec;
    segmentInfo.start_time_sec_eeglab = inputXminSec + startTimeFromFirstSampleSec;
    segmentInfo.end_time_sec_last_sample_eeglab = inputXminSec + endTimeLastSampleFromFirstSampleSec;
    segmentInfo.end_time_sec_exclusive_eeglab = inputXminSec + endTimeExclusiveFromFirstSampleSec;
    segmentInfo.start_time_sec = startTimeFromFirstSampleSec;
    segmentInfo.end_time_sec = endTimeLastSampleFromFirstSampleSec;
    segmentInfo.end_time_sec_last_sample = segmentInfo.end_time_sec;
    segmentInfo.end_time_sec_exclusive = endTimeExclusiveFromFirstSampleSec;
    segmentInfo.segment_interval_convention = ['Sample-origin times are relative to the first input sample. ' ...
        'EEGLAB times include EEG.xmin. Exclusive end times omit the endpoint.'];
    segmentInfo.output_time_reset_to_zero = logical(cfg.resetSelectedSegmentTimeToZero);
    segmentInfo.segment_length_sec_requested = cfg.segmentLengthSec;
    segmentInfo.segment_length_samples = segSamp;
    segmentInfo.segment_length_sec_actual = segSamp / srate;
    segmentInfo.candidate_step_sec = stepSamp / srate;
    segmentInfo.candidate_start_samples = uint32(starts);
    segmentInfo.candidate_final_start_appended = any(diff(starts) ~= stepSamp);
    segmentInfo.final_candidate_start_sample = finalStart;
    segmentInfo.num_candidates_total = nCandidates;
    segmentInfo.num_candidates_prescreen_passed = nCandidates - prescreenFlagCount;
    segmentInfo.num_candidates_prescreen_flagged = prescreenFlagCount;
    segmentInfo.num_candidates_fullqc_evaluated = numel(fullCandidateIdx);
    segmentInfo.num_candidates_fullqc_passed = nFullPass;
    segmentInfo.selection_policy = selectionPolicy;
    segmentInfo.selection_rule = selectionRule;
    segmentInfo.selection_status = selectionStatus;
    segmentInfo.qc_tier = qcTier;
    segmentInfo.quality_flag_summary = flagSummary;
    segmentInfo.passed_all_full_qc = passedAllFullQC;
    segmentInfo.selected_prescreen_score = selectedPrescreenScore;
    segmentInfo.selected_score = selectedScore;
    segmentInfo.selected_candidate_prescreen_flagged = preInfos(selectedIdx).amp_fail;
    segmentInfo.fail_count = failCount;
    segmentInfo.failed_criteria = selectedQ.failed_criteria;
    if isempty(selectedQ.failed_criteria)
        segmentInfo.quality_flag_summary = '';
    else
        segmentInfo.quality_flag_summary = strjoin(format_quality_rejection_reasons(selectedQ, cfg), '; ');
    end
    segmentInfo.quality_details = selectedQ;

    if verbose
        fprintf('[QC][%s] SELECTED @%.2f-%.2f s [exclusive end] | qc_tier=%s | score=%.4f%s', ...
            fileName, segmentInfo.start_time_sec, segmentInfo.end_time_sec_exclusive, ...
            qcTier, selectedScore, newline);
    end
end

function [score, pre] = compute_prescreen_quality_score(seg, cfg, srate)
    ampAbs = abs(seg);
    ampQuantile = compute_percentile_along_dimension(ampAbs, cfg.quality.prescreenAmplitudeQuantile, 2);
    passChannel = ampQuantile < cfg.absoluteAmplitudeQuantileThresholdMicrovolt;
    passRatio = mean(passChannel);

    pre = struct('amp_fail', false, 'amp_peak', NaN, 'amp_pass_ratio', NaN, ...
        'amp_q_max', NaN, 'grad_pass_ratio_fast', NaN, ...
        'kurt_pass_ratio_fast', NaN, 'nonflat_channel_ratio_fast', NaN, ...
        'near_flat_channel_count_fast', NaN, 'start_sec', NaN);
    pre.amp_peak = max(ampAbs(:));
    pre.amp_pass_ratio = passRatio;
    pre.amp_q_max = max(ampQuantile(:));

    pre.amp_fail = passRatio < cfg.quality.prescreenAmplitudePassRatio;
    if pre.amp_fail && isfield(cfg.quality, 'prescreenActsAsHardGate') && cfg.quality.prescreenActsAsHardGate
        score = -Inf;
        return;
    end

    [~, gradRatioFast] = quantify_temporal_gradient_quality(seg, srate, cfg, true);
    pre.grad_pass_ratio_fast = gradRatioFast;

    [kurtosisByChannel, kurtosisInfo] = estimate_channel_population_kurtosis(seg, cfg);
    kdev = abs(kurtosisByChannel - 3);
    nonFlatMask = ~kurtosisInfo.near_flat_channel_mask(:);
    kurtPassChannel = nonFlatMask & (kdev(:) < cfg.quality.kurtosisMaxDeviation);
    pre.kurt_pass_ratio_fast = mean(kurtPassChannel);
    pre.nonflat_channel_ratio_fast = mean(nonFlatMask);
    pre.near_flat_channel_count_fast = kurtosisInfo.near_flat_channel_count;

    score = 0.5 * passRatio + 0.3 * gradRatioFast + 0.2 * pre.kurt_pass_ratio_fast;
end

function quality = quantify_segment_quality(segment, cfg, srate)
    quality = struct();

    [ptpPeak, ptpInfo] = compute_windowed_peak_to_peak_amplitude(segment, ...
        cfg.quality.fullAmplitudeWindowSec, cfg.quality.fullAmplitudeStepSec, srate);
    ampPassChannel = ptpPeak < cfg.peakToPeakAmplitudeThresholdMicrovolt;
    ampPassRatio = mean(ampPassChannel);

    quality.amplitude_pass_ratio = ampPassRatio;
    quality.amplitude_ok = ampPassRatio >= cfg.quality.fullAmplitudePassRatio;
    quality.amplitude_score = ampPassRatio;
    quality.absolute_amplitude_quantile_threshold_microvolt = cfg.absoluteAmplitudeQuantileThresholdMicrovolt;
    quality.peak_to_peak_amplitude_threshold_microvolt = cfg.peakToPeakAmplitudeThresholdMicrovolt;
    quality.amplitude_peak_abs = max(abs(segment(:)));
    quality.amplitude_ptp_peak = max(ptpPeak(:));
    quality.amplitude_ptp_by_channel = ptpPeak(:)';
    quality.amplitude_ptp_info = ptpInfo;

    channelVariance = var(double(segment), 0, 2);
    medVar = median(channelVariance);
    madVar = median(abs(channelVariance - medVar)) / 0.6745;
    madVar = max(madVar, eps);
    zVar = abs((channelVariance - medVar) / madVar);
    varianceWithin = mean(zVar < 3);

    quality.variance_within = varianceWithin;
    quality.variance_ok = varianceWithin >= cfg.quality.varianceWithinRatio;
    quality.variance_score = varianceWithin;
    quality.channel_variance = channelVariance(:)';
    quality.channel_variance_robust_z = zVar(:)';

    [kurtosisByChannel, kurtosisInfo] = estimate_channel_population_kurtosis(segment, cfg);
    kurtosisDeviation = abs(kurtosisByChannel - 3);
    nonFlatMask = ~kurtosisInfo.near_flat_channel_mask(:);
    kurtosisPassChannel = nonFlatMask & (kurtosisDeviation(:) < cfg.quality.kurtosisMaxDeviation);
    kurtosisPassRatio = mean(kurtosisPassChannel);
    nonFlatChannelRatio = mean(nonFlatMask);
    flatChannelOK = nonFlatChannelRatio >= cfg.quality.flatChannelPassRatio;
    kurtosisDistributionOK = kurtosisPassRatio >= cfg.quality.kurtosisPassRatio;

    quality.kurtosis_pass_ratio = kurtosisPassRatio;
    quality.kurtosis_distribution_ok = kurtosisDistributionOK;
    quality.kurtosis_dev_max = max(kurtosisDeviation(:));
    quality.kurtosis_by_channel = kurtosisByChannel(:)';
    quality.kurtosis_deviation_by_channel = kurtosisDeviation(:)';
    quality.kurtosis_pass_channel_mask = kurtosisPassChannel(:)';
    quality.flat_channel_ok = flatChannelOK;
    quality.nonflat_channel_ratio = nonFlatChannelRatio;
    quality.near_flat_channel_count = kurtosisInfo.near_flat_channel_count;
    quality.near_flat_channel_mask = kurtosisInfo.near_flat_channel_mask(:)';
    quality.near_flat_variance_threshold = kurtosisInfo.near_flat_variance_threshold;
    quality.channel_variance_for_kurtosis = kurtosisInfo.channel_variance(:)';
    quality.kurtosis_ok = kurtosisDistributionOK && flatChannelOK;
    quality.kurtosis_score = min(kurtosisPassRatio, nonFlatChannelRatio);

    [spectralScore, spectralPassRatio, spectralInfo] = quantify_spectral_slope_quality(segment, srate, cfg);
    quality.spectral_score = spectralScore;
    quality.spectral_pass_ratio = spectralPassRatio;
    quality.spectral_ok = spectralPassRatio >= cfg.quality.spectralPassRatio;
    quality.spectral_info = spectralInfo;

    [gradientOK, gradientPassRatio, gradientInfo] = quantify_temporal_gradient_quality(segment, srate, cfg, false);
    quality.gradient_ok = gradientOK;
    quality.gradient_pass_ratio = gradientPassRatio;
    quality.gradient_score = gradientPassRatio;
    quality.gradient_info = gradientInfo;

    w = cfg.quality.weights;
    weightSum = w.amplitude + w.variance + w.kurtosis + w.spectral + w.gradient;
    rawScore = (w.amplitude * quality.amplitude_score + ...
                w.variance  * quality.variance_score  + ...
                w.kurtosis  * quality.kurtosis_score  + ...
                w.spectral  * quality.spectral_score  + ...
                w.gradient  * quality.gradient_score) / weightSum;

    quality.raw_composite_score = rawScore;
    quality.composite_score = rawScore;
    quality.is_accepted = quality.amplitude_ok && quality.variance_ok && ...
        quality.kurtosis_ok && quality.spectral_ok && quality.gradient_ok;
    quality.failed_criteria = derive_failed_quality_criteria(quality);
end

function failedCriteria = derive_failed_quality_criteria(q)
    failedCriteria = {};
    if ~q.amplitude_ok
        failedCriteria{end+1} = 'amplitude';
    end
    if ~q.variance_ok
        failedCriteria{end+1} = 'variance';
    end
    if ~q.kurtosis_ok
        failedCriteria{end+1} = 'kurtosis';
    end
    if ~q.spectral_ok
        failedCriteria{end+1} = 'spectral';
    end
    if ~q.gradient_ok
        failedCriteria{end+1} = 'gradient';
    end
end

function reasons = format_quality_rejection_reasons(q, cfg)
    reasons = {};
    if ~q.amplitude_ok
        reasons{end+1} = sprintf('Amplitude ch_pass=%.2f < %.2f; max PTP=%.2f uV; PTP threshold=%.2f uV', ...
            q.amplitude_pass_ratio, cfg.quality.fullAmplitudePassRatio, q.amplitude_ptp_peak, ...
            cfg.peakToPeakAmplitudeThresholdMicrovolt);
    end
    if ~q.variance_ok
        reasons{end+1} = sprintf('Variance within=%.2f < %.2f', ...
            q.variance_within, cfg.quality.varianceWithinRatio);
    end
    if ~q.kurtosis_ok
        if isfield(q, 'flat_channel_ok') && ~q.flat_channel_ok
            reasons{end+1} = sprintf(['Kurtosis/flat-channel QC failed: kurtosis_pass=%.2f threshold=%.2f; ' ...
                'nonflat_ch=%.2f threshold=%.2f; near_flat_ch=%d; max |k-3|=%.2f'], ...
                q.kurtosis_pass_ratio, cfg.quality.kurtosisPassRatio, q.nonflat_channel_ratio, ...
                cfg.quality.flatChannelPassRatio, q.near_flat_channel_count, q.kurtosis_dev_max);
        else
            reasons{end+1} = sprintf('Kurtosis pass=%.2f < %.2f; max |k-3|=%.2f', ...
                q.kurtosis_pass_ratio, cfg.quality.kurtosisPassRatio, q.kurtosis_dev_max);
        end
    end
    if ~q.spectral_ok
        reasons{end+1} = sprintf('Spectral pass=%.2f < %.2f; score=%.2f', ...
            q.spectral_pass_ratio, cfg.quality.spectralPassRatio, q.spectral_score);
    end
    if ~q.gradient_ok
        reasons{end+1} = sprintf('Gradient pass=%.2f < %.2f', ...
            q.gradient_pass_ratio, cfg.quality.gradientPassRatio);
    end
    if isempty(reasons)
        reasons = {'Unknown failure'};
    end
end

function [ptpPeak, info] = compute_windowed_peak_to_peak_amplitude(segment, winSec, stepSec, srate)
    [nChannels, nSamples] = size(segment);
    winSamples = max(1, round(winSec * srate));
    stepSamples = max(1, round(stepSec * srate));

    if nSamples <= winSamples
        starts = 1;
        winSamples = nSamples;
    else
        starts = 1:stepSamples:(nSamples - winSamples + 1);
        finalStart = nSamples - winSamples + 1;
        if starts(end) ~= finalStart
            starts = [starts finalStart];
        end
    end

    try
        maxForward = movmax(segment, [0 winSamples-1], 2);
        minForward = movmin(segment, [0 winSamples-1], 2);
        ptpAtStarts = maxForward(:, starts) - minForward(:, starts);
        ptpPeak = max(ptpAtStarts, [], 2);
        implementation = 'movmax/movmin forward window';
    catch
        ptpPeak = zeros(nChannels, 1);
        for iWin = 1:numel(starts)
            idx = starts(iWin):(starts(iWin) + winSamples - 1);
            thisPTP = max(segment(:, idx), [], 2) - min(segment(:, idx), [], 2);
            ptpPeak = max(ptpPeak, thisPTP);
        end
        implementation = 'explicit loop fallback';
    end

    info = struct();
    info.window_samples = winSamples;
    info.step_samples = stepSamples;
    info.window_sec = winSamples / srate;
    info.step_sec = stepSamples / srate;
    info.num_windows = numel(starts);
    info.starts = uint32(starts);
    info.implementation = implementation;
end

function [spectralScore, passRatio, info] = quantify_spectral_slope_quality(segment, srate, cfg)
    nChannels = size(segment, 1);
    slopes = nan(nChannels, 1);
    channelScores = zeros(nChannels, 1);

    slopeRange = cfg.quality.spectralSlopeRange;
    loSlope = slopeRange(1);
    hiSlope = slopeRange(2);
    midSlope = (loSlope + hiSlope) / 2;
    halfWidth = max((hiSlope - loSlope) / 2, eps);

    nSamples = size(segment, 2);
    winLength = min(nSamples, max(4, round(2 * srate)));
    win = hamming(winLength);
    noverlap = floor(0.5 * winLength);
    nfft = select_fft_length(winLength, srate);

    fLow = max([cfg.quality.spectralFrequencyRangeHz(1), cfg.expectedBandpassHz(1)]);
    fHigh = min([cfg.quality.spectralFrequencyRangeHz(2), cfg.expectedBandpassHz(2), srate/2 - 0.5]);
    if fHigh <= fLow
        spectralScore = 0;
        passRatio = 0;
        info = struct('reason', 'Invalid spectral frequency range after Nyquist/bandpass clamping.');
        return;
    end

    [pxxMatrix, f] = pwelch(segment.', win, noverlap, nfft, srate);
    mask = (f >= fLow) & (f <= fHigh);
    if nnz(mask) < 5
        spectralScore = 0;
        passRatio = 0;
        info = struct('reason', 'Too few frequency bins for spectral slope estimation.', ...
            'frequency_range_hz', [fLow fHigh], 'num_frequency_bins', nnz(mask));
        return;
    end

    logPower = log10(max(pxxMatrix(mask, :), realmin('double')));
    logFreq = log10(f(mask));

    try
        logFreqQuery = linspace(logFreq(1), logFreq(end), 64).';
        logPowerQuery = interp1(logFreq, logPower, logFreqQuery, 'pchip');
    catch
        nQuery = min(32, numel(logFreq));
        logFreqQuery = linspace(logFreq(1), logFreq(end), nQuery).';
        logPowerQuery = interp1(logFreq, logPower, logFreqQuery, 'linear', 'extrap');
    end

    if cfg.quality.excludeAlpha
        alphaLo = cfg.quality.alphaMaskRangeHz(1);
        alphaHi = cfg.quality.alphaMaskRangeHz(2);
        freqGrid = 10.^logFreqQuery;
        keep = ~(freqGrid >= alphaLo & freqGrid <= alphaHi);
        if nnz(keep) >= 5
            logFreqQuery = logFreqQuery(keep);
            logPowerQuery = logPowerQuery(keep, :);
        end
    end

    for iCh = 1:nChannels
        slopes(iCh) = estimate_loglog_spectral_slope(logFreqQuery(:), logPowerQuery(:, iCh));
    end

    valid = isfinite(slopes);
    channelScores(valid) = max(0, 1 - abs(slopes(valid) - midSlope) / halfWidth);
    passChannel = valid & slopes >= loSlope & slopes <= hiSlope;
    passRatio = mean(passChannel);

    if any(valid)
        meanSlopeScore = mean(channelScores(valid));
        spectralScore = 0.5 * passRatio + 0.5 * meanSlopeScore;
    else
        meanSlopeScore = 0;
        spectralScore = 0;
    end

    info = struct();
    info.frequency_range_hz = [fLow fHigh];
    info.frequency_range_requested_hz = cfg.quality.spectralFrequencyRangeHz;
    info.slope_range = slopeRange;
    info.slopes_by_channel = slopes(:)';
    info.valid_channel_ratio = mean(valid);
    info.pass_channel_mask = passChannel(:)';
    info.channel_scores = channelScores(:)';
    info.mean_center_weighted_slope_score = meanSlopeScore;
    info.continuous_score_method = '0.5*pass_ratio + 0.5*mean(center-weighted slope score across valid channels)';
    info.window_length_samples = winLength;
    info.nfft = nfft;
    info.noverlap = noverlap;
    info.alpha_excluded = cfg.quality.excludeAlpha;
end

function slope = estimate_loglog_spectral_slope(logFreq, logPower)
    valid = isfinite(logFreq) & isfinite(logPower);
    x = logFreq(valid);
    y = logPower(valid);

    if numel(x) < 5
        slope = NaN;
        return;
    end

    medX = median(x);
    medY = median(y);
    madX = median(abs(x - medX)) / 0.6745;
    madY = median(abs(y - medY)) / 0.6745;
    madX = max(madX, eps);
    madY = max(madY, eps);
    xz = (x - medX) / madX;
    yz = (y - medY) / madY;

    if exist('robustfit', 'file') == 2
        oldWarningState = warning('off', 'all');
        cleanupObj = onCleanup(@() warning(oldWarningState));
        try
            b = robustfit(xz, yz, 'huber', 1.345, 'on');
            slope = b(2) * (madY / madX);
            if isfinite(slope)
                return;
            end
        catch
        end
        try
            b = robustfit(xz, yz, 'bisquare', 4.685, 'on');
            slope = b(2) * (madY / madX);
            if isfinite(slope)
                return;
            end
        catch
        end
    end

    slope = estimate_theil_sen_slope(x, y);
    if isfinite(slope)
        return;
    end

    try
        q20 = compute_vector_percentile(x, 20);
        q80 = compute_vector_percentile(x, 80);
        keep = (x >= q20) & (x <= q80);
        p = polyfit(x(keep), y(keep), 1);
        slope = p(1);
    catch
        slope = NaN;
    end
end

function slope = estimate_theil_sen_slope(x, y)
    x = x(:);
    y = y(:);
    n = numel(x);
    if n < 3
        slope = NaN;
        return;
    end

    slopes = zeros(n*(n-1)/2, 1);
    idx = 0;
    for i = 1:(n-1)
        dx = x((i+1):n) - x(i);
        dy = y((i+1):n) - y(i);
        valid = dx ~= 0;
        nValid = nnz(valid);
        if nValid > 0
            slopes((idx+1):(idx+nValid)) = dy(valid) ./ dx(valid);
            idx = idx + nValid;
        end
    end

    if idx == 0
        slope = NaN;
    else
        slope = median(slopes(1:idx));
    end
end

function [ok, passRatio, info] = quantify_temporal_gradient_quality(segment, srate, cfg, fastMode)
    X = double(segment);

    if ~fastMode && cfg.quality.gradientUseBandlimit
        X = apply_qc_bandpass_filter(X, srate, cfg.quality.gradientBandHz, cfg.quality.gradientFilterDesignOrder);
    end

    gradientData = diff(X, 1, 2);
    medGradient = median(gradientData, 2);
    madGradient = median(abs(gradientData - medGradient), 2) / 0.6745;
    madGradient = max(madGradient, eps);
    gradientZ = abs(gradientData - medGradient) ./ madGradient;

    zQuantile = compute_percentile_along_dimension(gradientZ, cfg.quality.gradientQuantile, 2);
    passChannel = zQuantile < cfg.quality.gradientZThreshold;
    passRatio = mean(passChannel);
    ok = passRatio >= cfg.quality.gradientPassRatio;

    info = struct();
    info.fast_mode = logical(fastMode);
    info.quantile = cfg.quality.gradientQuantile;
    info.z_threshold = cfg.quality.gradientZThreshold;
    info.pass_channel_mask = passChannel(:)';
    info.z_quantile_by_channel = zQuantile(:)';
    info.bandlimited = ~fastMode && cfg.quality.gradientUseBandlimit;
    if info.bandlimited
        info.gradient_band_hz_requested = cfg.quality.gradientBandHz;
    end
end

function Xf = apply_qc_bandpass_filter(X, srate, bandHz, designOrder)
    nyquistHz = srate / 2;
    lowHz = max(0.1, bandHz(1));
    highHz = min([bandHz(2), nyquistHz * 0.90]);

    if lowHz >= highHz
        Xf = X;
        return;
    end

    designOrder = max(1, round(designOrder));
    Wn = [lowHz highHz] / nyquistHz;
    [z, p, k] = butter(designOrder, Wn, 'bandpass');
    if any(abs(p) >= 1)
        error('Unstable gradient-QC Butterworth filter for [%.3f %.3f] Hz.', lowHz, highHz);
    end
    [sos, g] = zp2sos(z, p, k);
    Xf = apply_zero_phase_sos_filter(X.', sos, g).';
end

function Y = apply_zero_phase_sos_filter(X, sos, g)
    try
        Y = filtfilt(sos, g, X);
    catch
        try
            [b, a] = sos2tf(sos, g);
            Y = filtfilt(b, a, X);
        catch ME
            error('filtfilt failed for SOS filter and transfer-function fallback: %s', ME.message);
        end
    end
end

function [k, info] = estimate_channel_population_kurtosis(X, cfg)
    X = double(X);
    mu = mean(X, 2);
    Xc = X - mu;
    m2 = mean(Xc.^2, 2);
    m4 = mean(Xc.^4, 2);

    if nargin < 2 || isempty(cfg) || ~isfield(cfg, 'quality')
        cfg = struct('quality', struct());
    end
    if ~isfield(cfg.quality, 'nearFlatVarianceAbsoluteThresholdMicrovoltSquared')
        cfg.quality.nearFlatVarianceAbsoluteThresholdMicrovoltSquared = 1e-12;
    end
    if ~isfield(cfg.quality, 'nearFlatVarianceRelativeTolerance')
        cfg.quality.nearFlatVarianceRelativeTolerance = 1e-10;
    end

    finiteVar = m2(isfinite(m2));
    finitePositiveVar = finiteVar(finiteVar > 0);
    if isempty(finitePositiveVar)
        robustVarianceScale = 0;
    else
        robustVarianceScale = median(finitePositiveVar);
    end
    absoluteFloor = cfg.quality.nearFlatVarianceAbsoluteThresholdMicrovoltSquared;
    relativeFloor = cfg.quality.nearFlatVarianceRelativeTolerance * max(robustVarianceScale, absoluteFloor);
    nearFlatThreshold = max([realmin('double'), absoluteFloor, relativeFloor]);
    nearFlatMask = ~isfinite(m2) | (m2 <= nearFlatThreshold);

    k = Inf(size(m2));
    valid = ~nearFlatMask;
    k(valid) = m4(valid) ./ (m2(valid).^2);
    k(~isfinite(k)) = Inf;

    info = struct();
    info.channel_variance = m2(:);
    info.robust_variance_scale = robustVarianceScale;
    info.near_flat_variance_threshold = nearFlatThreshold;
    info.near_flat_channel_mask = nearFlatMask(:);
    info.near_flat_channel_count = sum(nearFlatMask(:));
    info.nonflat_channel_ratio = mean(~nearFlatMask(:));
    info.method = ['Population kurtosis m4/m2^2; channels with variance at or below ' ...
        'max(realmin, absolute floor, relative floor times median positive channel variance) are treated as near-flat and assigned Inf kurtosis.'];
end

function nfft = select_fft_length(winLength, srate)
    nfftFromWindow = 2^nextpow2(winLength);
    nfftFromResolution = 2^nextpow2(max(1, round(2 * srate)));
    nfft = max(nfftFromWindow, nfftFromResolution);
    nfft = min(nfft, 16384);
end

function q = compute_percentile_along_dimension(X, p, dim)
    if nargin < 3
        dim = 1;
    end
    X = double(X);
    if isempty(X)
        q = NaN;
        return;
    end

    try
        q = prctile(X, p, dim);
        return;
    catch
    end

    if dim == 1
        Xs = sort(X, 1);
        n = size(Xs, 1);
        pos = 1 + (p/100) * (n - 1);
        lo = max(1, floor(pos));
        hi = min(n, ceil(pos));
        w = pos - lo;
        q = (1-w) * Xs(lo, :) + w * Xs(hi, :);
    elseif dim == 2
        Xs = sort(X, 2);
        n = size(Xs, 2);
        pos = 1 + (p/100) * (n - 1);
        lo = max(1, floor(pos));
        hi = min(n, ceil(pos));
        w = pos - lo;
        q = (1-w) * Xs(:, lo) + w * Xs(:, hi);
    else
        error('compute_percentile_along_dimension fallback supports dim=1 or dim=2 only.');
    end
end

function q = compute_vector_percentile(x, p)
    x = sort(double(x(:)));
    x = x(isfinite(x));
    if isempty(x)
        q = NaN;
        return;
    end
    n = numel(x);
    pos = 1 + (p/100) * (n - 1);
    lo = max(1, floor(pos));
    hi = min(n, ceil(pos));
    w = pos - lo;
    q = (1-w) * x(lo) + w * x(hi);
end

function validate_channel_labels_and_montage(EEG, cfg, fileName)
    channelLabels = string({EEG.chanlocs.labels});
    normalizedLabels = normalize_channel_labels_for_seg90qc(channelLabels);

    if any(strlength(normalizedLabels) == 0)
        error('EEGSegmentExtraction:StructuralExclusion', ...
            '[%s] One or more channel labels become empty after alphanumeric normalization.', fileName);
    end
    uniqueLabels = unique(normalizedLabels, 'stable');
    if numel(uniqueLabels) ~= numel(normalizedLabels)
        duplicateMask = false(size(normalizedLabels));
        for iLabel = 1:numel(uniqueLabels)
            duplicateMask = duplicateMask | (normalizedLabels == uniqueLabels(iLabel) & sum(normalizedLabels == uniqueLabels(iLabel)) > 1);
        end
        duplicateLabels = unique(normalizedLabels(duplicateMask), 'stable');
        error('EEGSegmentExtraction:StructuralExclusion', ...
            '[%s] Duplicate channel labels were detected after normalization: %s.', ...
            fileName, char(strjoin(duplicateLabels(:)', ', ')));
    end

    if isfield(cfg, 'enforceExpectedChannelLabels') && cfg.enforceExpectedChannelLabels
        if ~isfield(cfg, 'expectedChannelLabels') || isempty(cfg.expectedChannelLabels)
            error('EEGSegmentExtraction:StructuralExclusion', ...
                '[%s] cfg.enforceExpectedChannelLabels=true but cfg.expectedChannelLabels is empty.', fileName);
        end
        expectedLabels = normalize_channel_labels_for_seg90qc(cfg.expectedChannelLabels);
        if numel(expectedLabels) ~= EEG.nbchan
            error('EEGSegmentExtraction:StructuralExclusion', ...
                '[%s] cfg.expectedChannelLabels has %d labels but EEG.nbchan=%d.', ...
                fileName, numel(expectedLabels), EEG.nbchan);
        end
        if any(normalizedLabels(:) ~= expectedLabels(:))
            mismatchIdx = find(normalizedLabels(:) ~= expectedLabels(:));
            firstMismatch = mismatchIdx(1);
            missingExpected = setdiff(expectedLabels, normalizedLabels, 'stable');
            unexpectedActual = setdiff(normalizedLabels, expectedLabels, 'stable');
            error('EEGSegmentExtraction:StructuralExclusion', ...
                ['[%s] Channel labels/order do not match the expected canonical montage. ' ...
                 'First mismatch at channel %d: actual=%s, expected=%s. Missing expected labels: %s. Unexpected actual labels: %s.'], ...
                fileName, firstMismatch, char(channelLabels(firstMismatch)), char(string(cfg.expectedChannelLabels(firstMismatch))), ...
                join_or_none(missingExpected), join_or_none(unexpectedActual));
        end
    end

    if isfield(cfg, 'enforceUpstreamFinalMontageMetadata') && cfg.enforceUpstreamFinalMontageMetadata
        validate_upstream_final_montage_metadata(EEG, cfg, fileName, normalizedLabels);
    end
end

function labelsNorm = normalize_channel_labels_for_seg90qc(labelsIn)
    labelsNorm = upper(strtrim(string(labelsIn(:))));
    labelsNorm = regexprep(labelsNorm, '[^A-Z0-9]', '');
end

function validate_upstream_final_montage_metadata(EEG, cfg, fileName, normalizedLabels)
    if ~isfield(EEG, 'etc') || ~isfield(EEG.etc, 'preproc') || ...
            ~isfield(EEG.etc.preproc, 'montage') || ...
            ~isfield(EEG.etc.preproc.montage, 'afterFinalREST')
        error('EEGSegmentExtraction:StructuralExclusion', ...
            '[%s] EEG.etc.preproc.montage.afterFinalREST metadata is missing.', fileName);
    end

    afterFinalREST = EEG.etc.preproc.montage.afterFinalREST;
    if ~isfield(afterFinalREST, 'canonicalOrder') || isempty(afterFinalREST.canonicalOrder)
        error('EEGSegmentExtraction:StructuralExclusion', ...
            '[%s] Upstream afterFinalREST.canonicalOrder metadata is missing.', fileName);
    end
    [canonicalOrderOK, canonicalOrderReadable] = parse_scalar_logical_metadata(afterFinalREST.canonicalOrder);
    if ~canonicalOrderReadable
        error('EEGSegmentExtraction:StructuralExclusion', ...
            '[%s] Upstream afterFinalREST.canonicalOrder metadata is present but unreadable.', fileName);
    end
    if ~canonicalOrderOK
        error('EEGSegmentExtraction:StructuralExclusion', ...
            '[%s] Upstream montage metadata reports afterFinalREST.canonicalOrder=false.', fileName);
    end
    if ~isfield(afterFinalREST, 'labels') || isempty(afterFinalREST.labels)
        error('EEGSegmentExtraction:StructuralExclusion', ...
            '[%s] Upstream afterFinalREST.labels metadata is missing.', fileName);
    end

    metadataLabels = normalize_channel_labels_for_seg90qc(afterFinalREST.labels);
    if numel(metadataLabels) ~= numel(normalizedLabels) || any(metadataLabels(:) ~= normalizedLabels(:))
        error('EEGSegmentExtraction:StructuralExclusion', ...
            '[%s] Current channel labels/order do not match EEG.etc.preproc.montage.afterFinalREST.labels.', fileName);
    end

    if isfield(cfg, 'expectedChannelLabels') && ~isempty(cfg.expectedChannelLabels)
        expectedLabels = normalize_channel_labels_for_seg90qc(cfg.expectedChannelLabels);
        if numel(metadataLabels) ~= numel(expectedLabels) || any(metadataLabels(:) ~= expectedLabels(:))
            error('EEGSegmentExtraction:StructuralExclusion', ...
                '[%s] Upstream afterFinalREST.labels do not match cfg.expectedChannelLabels.', fileName);
        end
    end
end

function [tf, readable] = parse_scalar_logical_metadata(value)
    tf = false;
    readable = false;
    if isempty(value)
        return;
    end

    while iscell(value)
        if numel(value) ~= 1 || isempty(value{1})
            return;
        end
        value = value{1};
        if isempty(value)
            return;
        end
    end

    if islogical(value)
        if ~isscalar(value)
            return;
        end
        tf = logical(value);
        readable = true;
        return;
    end

    if isnumeric(value)
        if ~isscalar(value) || ~isfinite(double(value))
            return;
        end
        v = double(value);
        if v == 1
            tf = true;
            readable = true;
        elseif v == 0
            tf = false;
            readable = true;
        else
            tf = false;
            readable = false;
        end
        return;
    end

    if isstring(value)
        if ~isscalar(value) || any(ismissing(value), 'all')
            return;
        end
        s = lower(strtrim(value));
    elseif ischar(value)
        if ~isvector(value)
            return;
        end
        s = lower(strtrim(string(value(:).')));
    else
        return;
    end

    if strlength(s) == 0
        return;
    end

    trueTokens = ["true","t","yes","y","1","ok","pass","passed"];
    falseTokens = ["false","f","no","n","0","fail","failed"];
    if any(strcmp(s, trueTokens))
        tf = true;
        readable = true;
    elseif any(strcmp(s, falseTokens))
        tf = false;
        readable = true;
    end
end

function txt = join_or_none(values)
    values = string(values(:));
    values = values(strlength(strtrim(values)) > 0);
    if isempty(values)
        txt = 'none';
    else
        txt = char(strjoin(values(:)', ', '));
    end
end

function txt = join_text_values(values, delimiter)
    txt = '';
    if nargin < 2 || isempty(delimiter)
        delimiter = ', ';
    end
    if isempty(values)
        return;
    end
    try
        sx = string(values(:));
    catch
        return;
    end
    try
        sx = sx(~ismissing(sx));
    catch
    end
    sx = sx(strlength(strtrim(sx)) > 0);
    if ~isempty(sx)
        txt = char(strjoin(sx(:)', delimiter));
    end
end

function validate_preprocessed_eeg_dataset(EEG, cfg, fileName, preprocSummary)
    if ~isfield(EEG, 'data') || isempty(EEG.data)
        error('EEGSegmentExtraction:StructuralExclusion', '[%s] EEG.data is missing or empty.', fileName);
    end
    if ~isnumeric(EEG.data) || ~isreal(EEG.data)
        error('EEGSegmentExtraction:StructuralExclusion', '[%s] EEG.data must be a real numeric matrix.', fileName);
    end
    if cfg.requireContinuousData
        if ~ismatrix(EEG.data)
            error('EEGSegmentExtraction:StructuralExclusion', '[%s] EEG.data must be continuous 2-D data [channels x samples].', fileName);
        end
        trials = require_positive_integer_scalar_field(EEG, 'trials', fileName, ...
            ' for continuous resting-state data.');
        if trials ~= 1
            error('EEGSegmentExtraction:StructuralExclusion', ...
                '[%s] EEG.trials must be equal to 1 for continuous resting-state data; found %.0f.', fileName, trials);
        end
    end
    if ~isfield(EEG, 'srate') || ~(isnumeric(EEG.srate) || islogical(EEG.srate)) || ...
            ~isscalar(EEG.srate) || ~isfinite(double(EEG.srate)) || double(EEG.srate) <= 0
        error('EEGSegmentExtraction:StructuralExclusion', '[%s] EEG.srate is missing or invalid.', fileName);
    end
    srate = double(EEG.srate);
    get_eeg_xmin_seconds(EEG, fileName);
    nbchan = require_positive_integer_scalar_field(EEG, 'nbchan', fileName, '.');
    if nbchan ~= size(EEG.data, 1)
        error('EEGSegmentExtraction:StructuralExclusion', ...
            '[%s] EEG.nbchan=%.0f is inconsistent with size(EEG.data,1)=%.0f.', fileName, nbchan, size(EEG.data, 1));
    end
    if isfield(cfg, 'enforceExpectedChannelCount') && cfg.enforceExpectedChannelCount && ...
            isfield(cfg, 'expectedChannelCount') && ~isempty(cfg.expectedChannelCount) && ...
            nbchan ~= cfg.expectedChannelCount
        error('EEGSegmentExtraction:StructuralExclusion', '[%s] EEG.nbchan=%.0f does not match expected channel count %d.', ...
            fileName, nbchan, cfg.expectedChannelCount);
    end
    pnts = require_positive_integer_scalar_field(EEG, 'pnts', fileName, '.');
    if pnts ~= size(EEG.data, 2)
        error('EEGSegmentExtraction:StructuralExclusion', ...
            '[%s] EEG.pnts=%.0f is inconsistent with size(EEG.data,2)=%.0f.', fileName, pnts, size(EEG.data, 2));
    end
    if ~isfield(EEG, 'chanlocs') || numel(EEG.chanlocs) ~= nbchan || ~isfield(EEG.chanlocs, 'labels')
        error('EEGSegmentExtraction:StructuralExclusion', '[%s] EEG.chanlocs.labels are missing or inconsistent with EEG.nbchan.', fileName);
    end
    channelLabels = string({EEG.chanlocs.labels});
    if any(strlength(strtrim(channelLabels)) == 0)
        error('EEGSegmentExtraction:StructuralExclusion', '[%s] EEG.chanlocs contains one or more empty labels.', fileName);
    end
    validate_channel_labels_and_montage(EEG, cfg, fileName);
    if cfg.requireFiniteData && any(~isfinite(double(EEG.data(:))))
        error('EEGSegmentExtraction:StructuralExclusion', '[%s] EEG.data contains NaN or Inf.', fileName);
    end
    warn_if_amplitude_scale_suspicious(EEG, cfg, fileName);
    if cfg.enforceExpectedSamplingRate && ~isempty(cfg.expectedSamplingRateHz)
        if abs(srate - cfg.expectedSamplingRateHz) > cfg.samplingRateToleranceHz
            error('EEGSegmentExtraction:StructuralExclusion', '[%s] Sampling rate %.9g Hz does not match expected %.9g Hz.', ...
                fileName, srate, cfg.expectedSamplingRateHz);
        end
    end
    if pnts < round(cfg.segmentLengthSec * srate)
        error('EEGSegmentExtraction:StructuralExclusion', '[%s] Data duration %.3f s is shorter than required %.3f s.', ...
            fileName, pnts/srate, cfg.segmentLengthSec);
    end

    [hasBandpassMetadata, bandpassHz] = extract_bandpass_metadata(EEG);
    if hasBandpassMetadata
        if max(abs(double(bandpassHz(:)') - double(cfg.expectedBandpassHz(:)'))) > 1e-6
            if isfield(cfg, 'enforceExpectedBandpassMetadata') && cfg.enforceExpectedBandpassMetadata
                error('EEGSegmentExtraction:StructuralExclusion', '[%s] Stored band-pass metadata is [%g %g] Hz, expected [%g %g] Hz.', ...
                    fileName, bandpassHz(1), bandpassHz(2), cfg.expectedBandpassHz(1), cfg.expectedBandpassHz(2));
            else
                warning('EEGSegmentExtraction:UnexpectedBandpassMetadata', ...
                    '[%s] Stored band-pass metadata is [%g %g] Hz, expected [%g %g] Hz.', ...
                    fileName, bandpassHz(1), bandpassHz(2), cfg.expectedBandpassHz(1), cfg.expectedBandpassHz(2));
            end
        end
    elseif isfield(cfg, 'enforceBandpassMetadataPresence') && cfg.enforceBandpassMetadataPresence
        error('EEGSegmentExtraction:StructuralExclusion', ...
            '[%s] EEG.etc.preproc.filter.bandpass metadata is missing.', fileName);
    elseif isfield(cfg, 'warnIfBandpassMetadataMissing') && cfg.warnIfBandpassMetadataMissing
        warning('EEGSegmentExtraction:BandpassMetadataMissing', ...
            '[%s] EEG.etc.preproc.filter.bandpass metadata is missing.', fileName);
    end

    [hasReferenceMetadata, referenceType] = extract_reference_metadata(EEG);
    if hasReferenceMetadata
        if ~strcmpi(strtrim(referenceType), cfg.expectedReferenceType)
            if isfield(cfg, 'enforceExpectedReferenceMetadata') && cfg.enforceExpectedReferenceMetadata
                error('EEGSegmentExtraction:StructuralExclusion', ...
                    '[%s] Stored reference metadata is %s, expected %s.', ...
                    fileName, referenceType, cfg.expectedReferenceType);
            else
                warning('EEGSegmentExtraction:UnexpectedReferenceType', ...
                    '[%s] EEG.etc.reference.type is %s, expected %s.', ...
                    fileName, referenceType, cfg.expectedReferenceType);
            end
        end
    elseif isfield(cfg, 'enforceExpectedReferenceMetadata') && cfg.enforceExpectedReferenceMetadata && ...
            (~isfield(cfg, 'allowMissingReferenceMetadata') || ~cfg.allowMissingReferenceMetadata)
        error('EEGSegmentExtraction:StructuralExclusion', ...
            '[%s] EEG.etc.reference.type metadata is missing.', fileName);
    elseif isfield(cfg, 'warnIfReferenceMetadataMissing') && cfg.warnIfReferenceMetadataMissing
        warning('EEGSegmentExtraction:ReferenceMetadataMissing', ...
            '[%s] EEG.etc.reference.type metadata is missing. Continuing because data can still be segmented.', fileName);
    end

    if nargin >= 4
        validate_against_preprocessing_summary(EEG, cfg, fileName, preprocSummary);
    end
end

function summaryInfo = load_preprocessing_summary_table(cfg)
    summaryInfo = struct('enabled', false, 'available', false, 'file', '', 'table', table(), 'message', '');
    if ~isfield(cfg, 'usePreprocessingSummaryCrossCheck') || ~cfg.usePreprocessingSummaryCrossCheck
        summaryInfo.message = 'Preprocessing summary cross-check disabled.';
        return;
    end
    summaryInfo.enabled = true;

    candidateFiles = {};
    if isfield(cfg, 'preprocessingSummaryFile') && ~isempty(cfg.preprocessingSummaryFile)
        candidateFiles{end+1} = char(string(cfg.preprocessingSummaryFile));
    end
    candidateFiles{end+1} = fullfile(cfg.inputSetDirectory, 'preprocessing_qc_summary.xlsx');
    candidateFiles{end+1} = fullfile(cfg.inputSetDirectory, 'preprocessing_qc_summary.csv');
    candidateFiles{end+1} = fullfile(cfg.inputSetDirectory, 'preprocessing_qc_summary.mat');
    candidateFiles = unique(candidateFiles, 'stable');

    existingFile = '';
    for k = 1:numel(candidateFiles)
        if exist(candidateFiles{k}, 'file') == 2
            existingFile = candidateFiles{k};
            break;
        end
    end

    if isempty(existingFile)
        summaryInfo.message = sprintf('No preprocessing summary file was found. Checked: %s', strjoin(candidateFiles, '; '));
        if isfield(cfg, 'requirePreprocessingSummaryFile') && cfg.requirePreprocessingSummaryFile
            error('EEGSegmentExtraction:PreprocSummaryMissing', '%s', summaryInfo.message);
        end
        warning('EEGSegmentExtraction:PreprocSummaryMissing', '%s', summaryInfo.message);
        return;
    end

    try
        [~, ~, ext] = fileparts(existingFile);
        switch lower(ext)
            case '.mat'
                S = load(existingFile, '-mat');
                if isfield(S, 'summaryTable')
                    T = S.summaryTable;
                else
                    error('MAT summary does not contain summaryTable.');
                end
            otherwise
                T = readtable(existingFile, 'PreserveVariableNames', true);
        end
    catch ME
        summaryInfo.message = sprintf('Could not read preprocessing summary file %s: %s', existingFile, ME.message);
        if isfield(cfg, 'requirePreprocessingSummaryFile') && cfg.requirePreprocessingSummaryFile
            error('EEGSegmentExtraction:PreprocSummaryReadFailed', '%s', summaryInfo.message);
        end
        warning('EEGSegmentExtraction:PreprocSummaryReadFailed', '%s', summaryInfo.message);
        return;
    end

    summaryInfo.available = true;
    summaryInfo.file = existingFile;
    summaryInfo.table = T;
    summaryInfo.message = sprintf('Loaded preprocessing summary cross-check table with %d row(s): %s', height(T), existingFile);
    fprintf('Preprocessing summary cross-check: %s%s', summaryInfo.message, newline);
end

function validate_against_preprocessing_summary(EEG, cfg, fileName, summaryInfo)
    if nargin < 4 || isempty(summaryInfo) || ~isstruct(summaryInfo) || ...
            ~isfield(summaryInfo, 'available') || ~summaryInfo.available
        return;
    end
    T = summaryInfo.table;
    if isempty(T) || height(T) == 0
        issue_preprocessing_summary_problem(cfg, fileName, 'Preprocessing summary table is empty.');
        return;
    end

    if isfield(cfg, 'enforcePreprocessingSummaryRequiredColumns') && cfg.enforcePreprocessingSummaryRequiredColumns
        if isfield(cfg, 'preprocessingSummaryRequiredColumns') && ~isempty(cfg.preprocessingSummaryRequiredColumns)
            requiredColumns = cellstr(string(cfg.preprocessingSummaryRequiredColumns));
        else
            requiredColumns = {'Status','OutputFile','SrateAfterResampling', ...
                'DurationAfterResamplingSec','SelectedChannels','FinalReference','BandpassHz'};
        end
        missingColumns = setdiff(requiredColumns, T.Properties.VariableNames, 'stable');
        if ~isempty(missingColumns)
            issue_preprocessing_summary_problem(cfg, fileName, ...
                sprintf('Preprocessing summary is missing required column(s): %s.', strjoin(missingColumns, ', ')));
            return;
        end
    end

    rowIdx = find_preprocessing_summary_row(T, fileName);
    if isempty(rowIdx)
        issue_preprocessing_summary_problem(cfg, fileName, ...
            sprintf('Input file is not listed in the preprocessing summary: %s.', fileName));
        return;
    end
    rowIdx = rowIdx(1);

    actualDurationSec = double(EEG.pnts) / double(EEG.srate);
    durationToleranceSec = 1 / double(EEG.srate);
    if isfield(cfg, 'preprocessingSummaryDurationToleranceSec') && isfinite(cfg.preprocessingSummaryDurationToleranceSec)
        durationToleranceSec = cfg.preprocessingSummaryDurationToleranceSec;
    end

    status = lower(strtrim(get_table_scalar_string(T(rowIdx, :), 'Status')));
    if strlength(status) > 0 && status ~= "processed"
        issue_preprocessing_summary_problem(cfg, fileName, sprintf('Preprocessing summary Status is %s, expected processed.', status));
    elseif strlength(status) == 0
        issue_preprocessing_summary_problem(cfg, fileName, 'Preprocessing summary Status is empty.');
    end

    srateSummary = get_table_scalar_double(T(rowIdx, :), 'SrateAfterResampling');
    if ~isfinite(srateSummary)
        issue_preprocessing_summary_problem(cfg, fileName, 'Preprocessing summary SrateAfterResampling is missing or nonfinite.');
    else
        if abs(srateSummary - cfg.expectedSamplingRateHz) > cfg.samplingRateToleranceHz
            issue_preprocessing_summary_problem(cfg, fileName, sprintf('Preprocessing summary sampling rate %.9g Hz does not match expected %.9g Hz.', srateSummary, cfg.expectedSamplingRateHz));
        end
        if abs(srateSummary - double(EEG.srate)) > cfg.samplingRateToleranceHz
            issue_preprocessing_summary_problem(cfg, fileName, sprintf('Preprocessing summary sampling rate %.9g Hz does not match EEG.srate %.9g Hz.', srateSummary, EEG.srate));
        end
    end

    durationSummary = get_table_scalar_double(T(rowIdx, :), 'DurationAfterResamplingSec');
    if ~isfinite(durationSummary)
        issue_preprocessing_summary_problem(cfg, fileName, 'Preprocessing summary DurationAfterResamplingSec is missing or nonfinite.');
    else
        if durationSummary + 1e-9 < cfg.segmentLengthSec
            issue_preprocessing_summary_problem(cfg, fileName, sprintf('Preprocessing summary duration %.3f s is shorter than required %.3f s.', durationSummary, cfg.segmentLengthSec));
        end
        if abs(durationSummary - actualDurationSec) > durationToleranceSec
            issue_preprocessing_summary_problem(cfg, fileName, sprintf('Preprocessing summary duration %.6f s does not match EEG duration %.6f s.', durationSummary, actualDurationSec));
        end
    end

    nChanSummary = get_table_scalar_double(T(rowIdx, :), 'SelectedChannels');
    if ~isfinite(nChanSummary)
        issue_preprocessing_summary_problem(cfg, fileName, 'Preprocessing summary SelectedChannels is missing or nonfinite.');
    else
        if nChanSummary ~= EEG.nbchan
            issue_preprocessing_summary_problem(cfg, fileName, sprintf('Preprocessing summary channel count %.0f does not match EEG.nbchan=%d.', nChanSummary, EEG.nbchan));
        end
        if isfield(cfg, 'expectedChannelCount') && ~isempty(cfg.expectedChannelCount) && nChanSummary ~= cfg.expectedChannelCount
            issue_preprocessing_summary_problem(cfg, fileName, sprintf('Preprocessing summary channel count %.0f does not match expected %d.', nChanSummary, cfg.expectedChannelCount));
        end
    end

    refSummary = strtrim(get_table_scalar_string(T(rowIdx, :), 'FinalReference'));
    [hasReferenceMetadata, referenceType] = extract_reference_metadata(EEG);
    if strlength(refSummary) == 0
        issue_preprocessing_summary_problem(cfg, fileName, 'Preprocessing summary FinalReference is empty.');
    elseif ~strcmpi(refSummary, cfg.expectedReferenceType)
        issue_preprocessing_summary_problem(cfg, fileName, sprintf('Preprocessing summary FinalReference is %s, expected %s.', refSummary, cfg.expectedReferenceType));
    elseif hasReferenceMetadata && ~strcmpi(refSummary, referenceType)
        issue_preprocessing_summary_problem(cfg, fileName, sprintf('Preprocessing summary FinalReference %s does not match EEG.etc.reference.type %s.', refSummary, referenceType));
    end

    bpSummary = parse_numeric_pair_from_text(get_table_scalar_string(T(rowIdx, :), 'BandpassHz'));
    [hasBandpassMetadata, bandpassHz] = extract_bandpass_metadata(EEG);
    if numel(bpSummary) ~= 2 || any(~isfinite(bpSummary))
        issue_preprocessing_summary_problem(cfg, fileName, 'Preprocessing summary BandpassHz is missing or could not be parsed as [low high].');
    else
        if max(abs(double(bpSummary(:)') - double(cfg.expectedBandpassHz(:)'))) > 1e-6
            issue_preprocessing_summary_problem(cfg, fileName, sprintf('Preprocessing summary BandpassHz is [%g %g], expected [%g %g].', bpSummary(1), bpSummary(2), cfg.expectedBandpassHz(1), cfg.expectedBandpassHz(2)));
        end
        if hasBandpassMetadata && max(abs(double(bpSummary(:)') - double(bandpassHz(:)'))) > 1e-6
            issue_preprocessing_summary_problem(cfg, fileName, sprintf('Preprocessing summary BandpassHz [%g %g] does not match EEG metadata [%g %g].', bpSummary(1), bpSummary(2), bandpassHz(1), bandpassHz(2)));
        end
    end

    if table_has_variable(T, 'FinalMontageOK')
        finalMontageOK = get_table_scalar_logical(T(rowIdx, :), 'FinalMontageOK');
        if ~isscalar(finalMontageOK) || isnan(finalMontageOK) || ~logical(finalMontageOK)
            issue_preprocessing_summary_problem(cfg, fileName, 'Preprocessing summary FinalMontageOK is false or unreadable.');
        end
    end
end

function rowIdx = find_preprocessing_summary_row(T, fileName)
    rowIdx = [];
    candidates = {};
    if table_has_variable(T, 'OutputFile')
        candidates{end+1} = 'OutputFile';
    end
    if table_has_variable(T, 'File')
        candidates{end+1} = 'File';
    end
    for k = 1:numel(candidates)
        values = string(T.(candidates{k}));
        valuesBase = strings(size(values));
        for i = 1:numel(values)
            if ismissing(values(i))
                continue;
            end
            [~, b, e] = fileparts(char(values(i)));
            valuesBase(i) = string([b e]);
        end
        match = strcmpi(strtrim(values), fileName) | strcmpi(strtrim(valuesBase), fileName);
        if any(match)
            rowIdx = find(match);
            return;
        end
    end
end

function tf = table_has_variable(T, variableName)
    tf = istable(T) && ismember(variableName, T.Properties.VariableNames);
end

function issue_preprocessing_summary_problem(cfg, fileName, message)
    msg = sprintf('[%s] %s', fileName, message);
    if isfield(cfg, 'enforcePreprocessingSummaryMatch') && cfg.enforcePreprocessingSummaryMatch
        error('EEGSegmentExtraction:StructuralExclusion', '%s', msg);
    else
        warning('EEGSegmentExtraction:PreprocSummaryMismatch', '%s', msg);
    end
end

function s = get_table_scalar_string(T, variableName)
    s = "";
    if ~table_has_variable(T, variableName) || height(T) < 1
        return;
    end
    value = T.(variableName)(1);
    if iscell(value)
        value = value{1};
    end
    if isstring(value) || ischar(value)
        s = string(value);
    elseif isnumeric(value) || islogical(value)
        s = string(value);
    elseif iscategorical(value)
        s = string(value);
    else
        try
            s = string(value);
        catch
            s = "";
        end
    end
    try
        if any(ismissing(s), 'all')
            s = "";
        end
    catch
    end
end

function x = get_table_scalar_double(T, variableName)
    x = NaN;
    if ~table_has_variable(T, variableName) || height(T) < 1
        return;
    end
    value = T.(variableName)(1);
    if iscell(value)
        value = value{1};
    end
    if isnumeric(value) || islogical(value)
        x = double(value);
    else
        x = str2double(get_table_scalar_string(T, variableName));
    end
end

function tf = get_table_scalar_logical(T, variableName)
    tf = false;
    if ~table_has_variable(T, variableName) || height(T) < 1
        return;
    end
    value = T.(variableName)(1);
    [tfParsed, readable] = parse_scalar_logical_metadata(value);
    if readable
        tf = tfParsed;
    end
end

function x = parse_numeric_pair_from_text(value)
    if isnumeric(value) && numel(value) >= 2
        x = double(value(1:2));
        return;
    end
    txt = char(string(value));
    tokens = regexp(txt, '[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?', 'match');
    nums = str2double(tokens);
    nums = nums(isfinite(nums));
    if numel(nums) >= 2
        x = nums(1:2);
    else
        x = [NaN NaN];
    end
end

function [tf, bandpassHz] = extract_bandpass_metadata(EEG)
    tf = false;
    bandpassHz = [NaN NaN];
    if isfield(EEG, 'etc') && isfield(EEG.etc, 'preproc') && ...
            isfield(EEG.etc.preproc, 'filter') && ...
            isfield(EEG.etc.preproc.filter, 'bandpass')
        bp = EEG.etc.preproc.filter.bandpass;
        if isnumeric(bp) && numel(bp) == 2 && all(isfinite(double(bp(:))))
            bandpassHz = double(bp(:)');
            tf = true;
        end
    end
end

function [tf, referenceType] = extract_reference_metadata(EEG)
    tf = false;
    referenceType = '';
    if isfield(EEG, 'etc') && isfield(EEG.etc, 'reference') && ...
            isfield(EEG.etc.reference, 'type') && ~isempty(EEG.etc.reference.type)
        referenceType = char(string(EEG.etc.reference.type));
        referenceType = strtrim(referenceType);
        tf = strlength(string(referenceType)) > 0;
    end
end

function warn_if_amplitude_scale_suspicious(EEG, cfg, fileName)
    if ~isfield(cfg, 'warnIfAmplitudeScaleSuspicious') || ~cfg.warnIfAmplitudeScaleSuspicious
        return;
    end
    if ~isfield(cfg, 'assumedDataUnit') || ~strcmpi(char(string(cfg.assumedDataUnit)), 'microvolt')
        return;
    end
    if ~isfield(cfg, 'amplitudeScaleExpectedRangeMicrovolt') || numel(cfg.amplitudeScaleExpectedRangeMicrovolt) ~= 2
        return;
    end
    q = compute_vector_percentile(abs(double(EEG.data(:))), cfg.amplitudeScaleWarningQuantile);
    lo = cfg.amplitudeScaleExpectedRangeMicrovolt(1);
    hi = cfg.amplitudeScaleExpectedRangeMicrovolt(2);
    if isfinite(q) && (q < lo || q > hi)
        warning('EEGSegmentExtraction:SuspiciousAmplitudeScale', ...
            ['[%s] %.1f%% absolute-amplitude quantile is %.6g. The QC thresholds assume microvolt-scaled EEGLAB data. ' ...
             'Verify the input unit before interpreting amplitude-based QC.'], ...
            fileName, cfg.amplitudeScaleWarningQuantile, q);
    end
end

function verify_channel_label_identity(EEGReference, EEGCandidate, contextText)
    if ~isfield(EEGReference, 'chanlocs') || ~isfield(EEGCandidate, 'chanlocs') || ...
            numel(EEGReference.chanlocs) ~= numel(EEGCandidate.chanlocs)
        error('Channel-label identity check failed for %s: chanlocs are missing or length-mismatched.', contextText);
    end
    refLabels = normalize_channel_labels_for_seg90qc({EEGReference.chanlocs.labels});
    candidateLabels = normalize_channel_labels_for_seg90qc({EEGCandidate.chanlocs.labels});
    if numel(refLabels) ~= numel(candidateLabels) || any(refLabels(:) ~= candidateLabels(:))
        error('Channel-label identity check failed for %s: labels/order differ from the source dataset.', contextText);
    end
end

function verify_extracted_segment_integrity(EEGOriginal, EEGSegment, segmentInfo, cfg)
    expectedSamples = segmentInfo.segment_length_samples;
    if EEGSegment.pnts ~= expectedSamples
        error('Selected EEG.pnts=%d, but expected %d samples.', EEGSegment.pnts, expectedSamples);
    end
    if EEGSegment.nbchan ~= EEGOriginal.nbchan
        error('Selected EEG.nbchan=%d differs from original EEG.nbchan=%d.', EEGSegment.nbchan, EEGOriginal.nbchan);
    end
    verify_channel_label_identity(EEGOriginal, EEGSegment, 'selected in-memory segment');
    idx = segmentInfo.start_sample:segmentInfo.end_sample;
    originalSegment = double(EEGOriginal.data(:, idx));
    selectedData = double(EEGSegment.data);
    if ~isequal(size(originalSegment), size(selectedData))
        error('Selected data size does not match original segment size.');
    end
    maxAbsDiff = max(abs(originalSegment(:) - selectedData(:)));
    scale = max(1, max(abs(originalSegment(:))));
    if maxAbsDiff > cfg.selectionDataTolerance * scale
        error('Selected data differ from original segment. maxAbsDiff=%.6g, tolerance=%.6g.', ...
            maxAbsDiff, cfg.selectionDataTolerance * scale);
    end
    if any(~isfinite(selectedData(:)))
        error('Selected segment contains NaN or Inf.');
    end
end

function info = initialize_postsave_reload_info()
    info = struct();
    info.checked = false;
    info.status = 'not_checked';
    info.maxAbsDiff = NaN;
    info.message = '';
end

function info = verify_saved_segment_reload_integrity(EEGOriginal, outputName, outputPath, segmentInfo, cfg)
    info = initialize_postsave_reload_info();
    info.checked = true;
    info.status = 'FAIL';

    if exist(outputPath, 'file') ~= 2
        error('Post-save reload check failed because output .set is missing: %s', outputPath);
    end

    EEGReload = pop_loadset('filename', outputName, 'filepath', fileparts(outputPath));
    EEGReload = run_eeg_checkset_with_event_repair(EEGReload, cfg, outputName);

    expectedSamples = segmentInfo.segment_length_samples;
    if EEGReload.pnts ~= expectedSamples
        error('Reloaded output pnts=%d, expected %d: %s', EEGReload.pnts, expectedSamples, outputName);
    end
    if EEGReload.nbchan ~= EEGOriginal.nbchan
        error('Reloaded output nbchan=%d, expected %d: %s', EEGReload.nbchan, EEGOriginal.nbchan, outputName);
    end
    verify_channel_label_identity(EEGOriginal, EEGReload, ['post-save reload: ' outputName]);
    if ~isfield(EEGReload, 'etc') || ~isfield(EEGReload.etc, get_segment_metadata_field_name(cfg))
        error('Reloaded output lacks EEG.etc.%s metadata: %s', get_segment_metadata_field_name(cfg), outputName);
    end
    if any(~isfinite(double(EEGReload.data(:))))
        error('Reloaded output contains NaN or Inf: %s', outputName);
    end

    info.maxAbsDiff = NaN;
    if isfield(cfg, 'selfCheckReloadDataIdentity') && cfg.selfCheckReloadDataIdentity
        idx = segmentInfo.start_sample:segmentInfo.end_sample;
        originalSegment = double(EEGOriginal.data(:, idx));
        reloadedData = double(EEGReload.data);
        if ~isequal(size(originalSegment), size(reloadedData))
            error('Reloaded output data size mismatch: %s', outputName);
        end
        info.maxAbsDiff = max(abs(originalSegment(:) - reloadedData(:)));
        scale = max(1, max(abs(originalSegment(:))));
        if info.maxAbsDiff > cfg.selectionDataTolerance * scale
            error('Reloaded output data differ from original segment. maxAbsDiff=%.6g, tolerance=%.6g: %s', ...
                info.maxAbsDiff, cfg.selectionDataTolerance * scale, outputName);
        end
    end

    info.status = 'PASS';
    info.message = 'Output .set reload, metadata, dimensions, finite data, and data identity checks passed.';
end

function result = populate_result_from_segment_metadata(result, segmentInfo, outputName, outputPath)
    result.outputFile = outputName;
    result.outputPath = outputPath;
    result.startSample = segmentInfo.start_sample;
    result.endSample = segmentInfo.end_sample;
    result.startTimeSec = segmentInfo.start_time_sec;
    result.endTimeSec = segmentInfo.end_time_sec;
    result.endTimeSecLastSample = segmentInfo.end_time_sec;
    if isfield(segmentInfo, 'end_time_sec_exclusive')
        result.endTimeSecExclusive = segmentInfo.end_time_sec_exclusive;
    end
    if isfield(segmentInfo, 'input_xmin_sec')
        result.inputXminSec = segmentInfo.input_xmin_sec;
    end
    if isfield(segmentInfo, 'input_xmin_sec_available')
        result.inputXminSecAvailable = logical(segmentInfo.input_xmin_sec_available);
    end
    if isfield(segmentInfo, 'input_xmin_sec_inferred_zero')
        result.inputXminSecInferredZero = logical(segmentInfo.input_xmin_sec_inferred_zero);
    end
    if isfield(segmentInfo, 'start_time_sec_from_first_sample')
        result.startTimeSecFromFirstSample = segmentInfo.start_time_sec_from_first_sample;
    end
    if isfield(segmentInfo, 'end_time_sec_last_sample_from_first_sample')
        result.endTimeSecLastSampleFromFirstSample = segmentInfo.end_time_sec_last_sample_from_first_sample;
    end
    if isfield(segmentInfo, 'end_time_sec_exclusive_from_first_sample')
        result.endTimeSecExclusiveFromFirstSample = segmentInfo.end_time_sec_exclusive_from_first_sample;
    end
    if isfield(segmentInfo, 'start_time_sec_eeglab')
        result.startTimeSecEEGLAB = segmentInfo.start_time_sec_eeglab;
    end
    if isfield(segmentInfo, 'end_time_sec_last_sample_eeglab')
        result.endTimeSecLastSampleEEGLAB = segmentInfo.end_time_sec_last_sample_eeglab;
    end
    if isfield(segmentInfo, 'end_time_sec_exclusive_eeglab')
        result.endTimeSecExclusiveEEGLAB = segmentInfo.end_time_sec_exclusive_eeglab;
    end
    if isfield(segmentInfo, 'segment_interval_convention')
        result.segmentTimeConvention = segmentInfo.segment_interval_convention;
    end
    result.segmentSamples = segmentInfo.segment_length_samples;
    result.segmentDurationSec = segmentInfo.segment_length_sec_actual;
    result.numCandidatesTotal = segmentInfo.num_candidates_total;
    result.numCandidatesPrescreenPassed = segmentInfo.num_candidates_prescreen_passed;
    result.numCandidatesFullQCEvaluated = segmentInfo.num_candidates_fullqc_evaluated;
    result.numCandidatesFullQCPassed = segmentInfo.num_candidates_fullqc_passed;
    if isfield(segmentInfo, 'candidate_final_start_appended')
        result.candidateFinalStartAppended = logical(segmentInfo.candidate_final_start_appended);
    end
    result.selectionStatus = segmentInfo.selection_status;
    result.qcTier = segmentInfo.qc_tier;
    result.failedCriteria = strjoin(segmentInfo.failed_criteria, '; ');
    result.qualityFlagSummary = segmentInfo.quality_flag_summary;
    result.prescreenFlagged = logical(segmentInfo.selected_candidate_prescreen_flagged);
    result.numCandidatesPrescreenFlagged = segmentInfo.num_candidates_prescreen_flagged;
    if isfield(segmentInfo, 'selection_policy')
        result.selectionPolicy = segmentInfo.selection_policy;
    end
    result.selectionRule = segmentInfo.selection_rule;
    result.selectedPrescreenScore = segmentInfo.selected_prescreen_score;
    result.selectedScore = segmentInfo.selected_score;

    q = segmentInfo.quality_details;
    result.amplitudePassRatio = q.amplitude_pass_ratio;
    result.amplitudePeakAbs = q.amplitude_peak_abs;
    result.amplitudePTPPeak = q.amplitude_ptp_peak;
    result.varianceWithin = q.variance_within;
    result.kurtosisPassRatio = q.kurtosis_pass_ratio;
    result.kurtosisDeviationMax = q.kurtosis_dev_max;
    if isfield(q, 'nonflat_channel_ratio')
        result.nonFlatChannelRatio = q.nonflat_channel_ratio;
    end
    if isfield(q, 'near_flat_channel_count')
        result.nearFlatChannelCount = q.near_flat_channel_count;
    end
    if isfield(q, 'nonflat_channel_ratio')
        result.nearFlatChannelRatio = 1 - q.nonflat_channel_ratio;
    end
    if isfield(q, 'flat_channel_ok')
        result.flatChannelOK = q.flat_channel_ok;
    end
    result.spectralScore = q.spectral_score;
    result.spectralPassRatio = q.spectral_pass_ratio;
    result.gradientPassRatio = q.gradient_pass_ratio;
    result.amplitudeOK = q.amplitude_ok;
    result.varianceOK = q.variance_ok;
    result.kurtosisOK = q.kurtosis_ok;
    result.spectralOK = q.spectral_ok;
    result.gradientOK = q.gradient_ok;
    result.passedAllFullQC = q.is_accepted;
end

function validate_analysis_configuration(cfg)
    if ~isfield(cfg, 'inputSetDirectory') || isempty(cfg.inputSetDirectory)
        error('cfg.inputSetDirectory is required.');
    end
    if ~isfield(cfg, 'outputSetDirectory') || isempty(cfg.outputSetDirectory)
        error('cfg.outputSetDirectory is required.');
    end
    assert_positive_finite_scalar(cfg.segmentLengthSec, 'cfg.segmentLengthSec');
    assert_positive_finite_scalar(cfg.candidateStepSec, 'cfg.candidateStepSec');
    assert_positive_finite_scalar(cfg.absoluteAmplitudeQuantileThresholdMicrovolt, 'cfg.absoluteAmplitudeQuantileThresholdMicrovolt');
    assert_positive_finite_scalar(cfg.peakToPeakAmplitudeThresholdMicrovolt, 'cfg.peakToPeakAmplitudeThresholdMicrovolt');
    assert_positive_finite_scalar(cfg.quality.fullAmplitudeWindowSec, 'cfg.quality.fullAmplitudeWindowSec');
    assert_positive_finite_scalar(cfg.quality.fullAmplitudeStepSec, 'cfg.quality.fullAmplitudeStepSec');
    assert_positive_finite_scalar(cfg.quality.gradientZThreshold, 'cfg.quality.gradientZThreshold');
    assert_unit_interval_scalar(cfg.quality.prescreenAmplitudePassRatio, 'cfg.quality.prescreenAmplitudePassRatio');
    assert_unit_interval_scalar(cfg.quality.fullAmplitudePassRatio, 'cfg.quality.fullAmplitudePassRatio');
    assert_unit_interval_scalar(cfg.quality.varianceWithinRatio, 'cfg.quality.varianceWithinRatio');
    assert_unit_interval_scalar(cfg.quality.kurtosisPassRatio, 'cfg.quality.kurtosisPassRatio');
    assert_unit_interval_scalar(cfg.quality.flatChannelPassRatio, 'cfg.quality.flatChannelPassRatio');
    assert_unit_interval_scalar(cfg.quality.spectralPassRatio, 'cfg.quality.spectralPassRatio');
    assert_unit_interval_scalar(cfg.quality.gradientPassRatio, 'cfg.quality.gradientPassRatio');
    if numel(cfg.expectedBandpassHz) ~= 2 || cfg.expectedBandpassHz(1) >= cfg.expectedBandpassHz(2)
        error('cfg.expectedBandpassHz must be [low high] with low < high.');
    end
    if isfield(cfg, 'enforceExpectedChannelCount') && cfg.enforceExpectedChannelCount
        assert_positive_finite_scalar(cfg.expectedChannelCount, 'cfg.expectedChannelCount');
    end
    assert_nonnegative_finite_scalar(cfg.quality.nearFlatVarianceAbsoluteThresholdMicrovoltSquared, ...
        'cfg.quality.nearFlatVarianceAbsoluteThresholdMicrovoltSquared');
    assert_nonnegative_finite_scalar(cfg.quality.nearFlatVarianceRelativeTolerance, ...
        'cfg.quality.nearFlatVarianceRelativeTolerance');
    if numel(cfg.quality.spectralSlopeRange) ~= 2 || cfg.quality.spectralSlopeRange(1) >= cfg.quality.spectralSlopeRange(2)
        error('cfg.quality.spectralSlopeRange must be [low high] with low < high.');
    end
    if numel(cfg.quality.spectralFrequencyRangeHz) ~= 2 || cfg.quality.spectralFrequencyRangeHz(1) >= cfg.quality.spectralFrequencyRangeHz(2)
        error('cfg.quality.spectralFrequencyRangeHz must be [low high] with low < high.');
    end
    if numel(cfg.quality.gradientBandHz) ~= 2 || cfg.quality.gradientBandHz(1) >= cfg.quality.gradientBandHz(2)
        error('cfg.quality.gradientBandHz must be [low high] with low < high.');
    end
    if ~isfield(cfg, 'metadataFieldName') || ~isvarname(char(string(cfg.metadataFieldName)))
        error('cfg.metadataFieldName must be a valid MATLAB structure field name.');
    end
    if isfield(cfg, 'requireSummaryCsvFile') && ~islogical(cfg.requireSummaryCsvFile) && ...
            ~(isnumeric(cfg.requireSummaryCsvFile) && isscalar(cfg.requireSummaryCsvFile))
        error('cfg.requireSummaryCsvFile must be a logical scalar.');
    end
    if isfield(cfg, 'requireSummaryXlsxFile') && ~islogical(cfg.requireSummaryXlsxFile) && ...
            ~(isnumeric(cfg.requireSummaryXlsxFile) && isscalar(cfg.requireSummaryXlsxFile))
        error('cfg.requireSummaryXlsxFile must be a logical scalar.');
    end
    validSelectionPolicies = {'maximum_raw_score_with_qc_tiers','maximum_accepted_score_only'};
    if ~isfield(cfg, 'selectionPolicy') || ~ismember(char(string(cfg.selectionPolicy)), validSelectionPolicies)
        error('cfg.selectionPolicy must be one of: %s.', strjoin(validSelectionPolicies, ', '));
    end
    if strcmp(char(string(cfg.selectionPolicy)), 'maximum_accepted_score_only') && ...
            isfield(cfg, 'saveHighestScoringFlaggedSegment') && cfg.saveHighestScoringFlaggedSegment
        warning('EEGSegmentExtraction:SelectionPolicyOverridesFlaggedSaving', ...
            'cfg.selectionPolicy=maximum_accepted_score_only; cfg.saveHighestScoringFlaggedSegment is ignored for selection.');
    end
    if isfield(cfg, 'enforceExpectedChannelLabels') && cfg.enforceExpectedChannelLabels
        if ~isfield(cfg, 'expectedChannelLabels') || isempty(cfg.expectedChannelLabels)
            error('cfg.expectedChannelLabels must be nonempty when cfg.enforceExpectedChannelLabels=true.');
        end
        expectedLabels = normalize_channel_labels_for_seg90qc(cfg.expectedChannelLabels);
        if any(strlength(expectedLabels) == 0)
            error('cfg.expectedChannelLabels contains one or more empty labels after normalization.');
        end
        if numel(unique(expectedLabels)) ~= numel(expectedLabels)
            error('cfg.expectedChannelLabels contains duplicate labels after normalization.');
        end
        if isfield(cfg, 'enforceExpectedChannelCount') && cfg.enforceExpectedChannelCount && ...
                numel(expectedLabels) ~= cfg.expectedChannelCount
            error('cfg.expectedChannelLabels has %d labels but cfg.expectedChannelCount=%d.', ...
                numel(expectedLabels), cfg.expectedChannelCount);
        end
    end
    if isfield(cfg, 'enforcePreprocessingSummaryRequiredColumns') && cfg.enforcePreprocessingSummaryRequiredColumns
        if ~isfield(cfg, 'preprocessingSummaryRequiredColumns') || isempty(cfg.preprocessingSummaryRequiredColumns)
            error('cfg.preprocessingSummaryRequiredColumns must be nonempty when cfg.enforcePreprocessingSummaryRequiredColumns=true.');
        end
    end
    weightFields = {'amplitude','variance','kurtosis','spectral','gradient'};
    for k = 1:numel(weightFields)
        f = weightFields{k};
        if ~isfield(cfg.quality.weights, f) || ~isnumeric(cfg.quality.weights.(f)) || ...
                ~isscalar(cfg.quality.weights.(f)) || cfg.quality.weights.(f) < 0
            error('cfg.quality.weights.%s must be a nonnegative scalar.', f);
        end
    end
    weightSum = cfg.quality.weights.amplitude + cfg.quality.weights.variance + ...
        cfg.quality.weights.kurtosis + cfg.quality.weights.spectral + cfg.quality.weights.gradient;
    if weightSum <= 0
        error('At least one quality weight must be positive.');
    end
end

function validate_matlab_execution_environment(cfg)
    if exist(cfg.inputSetDirectory, 'dir') ~= 7
        error('Input folder does not exist: %s', cfg.inputSetDirectory);
    end

    requiredFunctions = {'pop_loadset','pop_saveset','eeg_checkset', ...
        'pwelch','hamming','butter','filtfilt','zp2sos','sos2tf'};
    missing = {};
    for k = 1:numel(requiredFunctions)
        if ~(exist(requiredFunctions{k}, 'file') == 2 || exist(requiredFunctions{k}, 'builtin') == 5)
            missing{end+1} = requiredFunctions{k};
        end
    end
    if ~isempty(missing)
        error('Missing required MATLAB/EEGLAB functions: %s', strjoin(missing, ', '));
    end
    if exist('robustfit', 'file') ~= 2
        warning('EEGSegmentExtraction:RobustfitUnavailable', ...
            'robustfit was not found. Spectral slope estimation will use Theil-Sen/polyfit fallbacks.');
    end
end

function report = evaluate_internal_consistency(results, cfg, summaryTable, summaryFiles, summaryWriteReport)
    if nargin < 4 || isempty(summaryFiles)
        summaryFiles = struct();
    end
    if nargin < 5 || isempty(summaryWriteReport)
        summaryWriteReport = struct();
    end

    report = struct();
    report.status = 'PASS';
    report.messages = {};
    report.optionalWarnings = {};
    report.summaryFiles = summaryFiles;
    report.summaryWriteReport = summaryWriteReport;

    requireSummaryCsv = ~isfield(cfg, 'requireSummaryCsvFile') || logical(cfg.requireSummaryCsvFile);
    requireSummaryXlsx = ~isfield(cfg, 'requireSummaryXlsxFile') || logical(cfg.requireSummaryXlsxFile);

    if isfield(summaryWriteReport, 'optionalWarnings') && ~isempty(summaryWriteReport.optionalWarnings)
        report.optionalWarnings = [report.optionalWarnings, summaryWriteReport.optionalWarnings];
    end

    if ~isempty(summaryWriteReport) && isfield(summaryWriteReport, 'status') && strcmp(summaryWriteReport.status, 'FAIL')
        report.status = 'FAIL';
        report.messages{end+1} = 'Summary table write report contains required-output failure(s).';
    end

    if isfield(summaryFiles, 'mat') && ~isempty(summaryFiles.mat)
        if exist(summaryFiles.mat, 'file') ~= 2
            report.status = 'FAIL';
            report.messages{end+1} = sprintf('Summary MAT file was not created: %s', summaryFiles.mat);
        end
    else
        report.status = 'FAIL';
        report.messages{end+1} = 'Summary MAT file path is missing from summaryFiles.';
    end

    if requireSummaryCsv
        if ~isfield(summaryFiles, 'csv') || isempty(summaryFiles.csv) || exist(summaryFiles.csv, 'file') ~= 2
            report.status = 'FAIL';
            if isfield(summaryFiles, 'csv')
                report.messages{end+1} = sprintf('Required summary CSV file was not created: %s', summaryFiles.csv);
            else
                report.messages{end+1} = 'Required summary CSV file path is missing from summaryFiles.';
            end
        end
        if isfield(summaryWriteReport, 'csvWritten') && ~summaryWriteReport.csvWritten
            report.status = 'FAIL';
            report.messages{end+1} = 'Summary write report indicates that required CSV output was not written.';
        end
        if isfield(summaryWriteReport, 'csvExists') && ~summaryWriteReport.csvExists
            report.status = 'FAIL';
            report.messages{end+1} = 'Summary write report indicates that required CSV output does not exist on disk.';
        end
    else
        if isfield(summaryWriteReport, 'csvWritten') && ~summaryWriteReport.csvWritten
            report.optionalWarnings{end+1} = 'Optional CSV summary was not written; self-check did not fail because cfg.requireSummaryCsvFile=false.';
        end
    end

    if requireSummaryXlsx
        if ~isfield(summaryFiles, 'xlsx') || isempty(summaryFiles.xlsx) || exist(summaryFiles.xlsx, 'file') ~= 2
            report.status = 'FAIL';
            if isfield(summaryFiles, 'xlsx')
                report.messages{end+1} = sprintf('Required summary XLSX file was not created: %s', summaryFiles.xlsx);
            else
                report.messages{end+1} = 'Required summary XLSX file path is missing from summaryFiles.';
            end
        end
        if isfield(summaryWriteReport, 'xlsxWritten') && ~summaryWriteReport.xlsxWritten
            report.status = 'FAIL';
            report.messages{end+1} = 'Summary write report indicates that required XLSX output was not written.';
        end
        if isfield(summaryWriteReport, 'xlsxExists') && ~summaryWriteReport.xlsxExists
            report.status = 'FAIL';
            report.messages{end+1} = 'Summary write report indicates that required XLSX output does not exist on disk.';
        end
        if isfield(summaryWriteReport, 'xlsxSheetChecked') && summaryWriteReport.xlsxSheetChecked && ...
                isfield(summaryWriteReport, 'xlsxSheetOK') && ~summaryWriteReport.xlsxSheetOK
            report.status = 'FAIL';
            report.messages{end+1} = sprintf('Required summary XLSX file does not contain the %s sheet.', summaryWriteReport.xlsxSheet);
        end
    else
        if isfield(summaryWriteReport, 'xlsxWritten') && ~summaryWriteReport.xlsxWritten
            report.optionalWarnings{end+1} = 'Optional XLSX summary was not written; self-check did not fail because cfg.requireSummaryXlsxFile=false.';
        end
        if isfield(summaryWriteReport, 'xlsxSheetChecked') && summaryWriteReport.xlsxSheetChecked && ...
                isfield(summaryWriteReport, 'xlsxSheetOK') && ~summaryWriteReport.xlsxSheetOK
            report.optionalWarnings{end+1} = 'Optional XLSX summary exists but Seg90QC sheet verification failed.';
        end
    end

    if height(summaryTable) ~= numel(results)
        report.status = 'FAIL';
        report.messages{end+1} = 'Summary table row count does not match results count.';
    end

    requiredSummaryColumns = {'Status','QCTier','SelectionStatus','SelectionPolicy','SelectionRule','PolicyNoOutput', ...
        'LoadMethod','LoadFallbackReason','DirectMatFallbackAttempted','DirectMatFallbackStatus','DirectMatFallbackError','InputChecksetStatus','InputChecksetError','EventMetadataDiscarded', ...
        'ExternalDataMaterializationAttempted','ExternalDataLoaded','ExternalDataAlreadyMaterialized', ...
        'ExternalDataStatus','ExternalDataFile','ExternalDataFileName','ExternalDataSourceField','ExternalDataCandidatePaths', ...
        'ExternalExpectedElements','ExternalExpectedBytes','ExternalActualBytes','ExternalReadValues', ...
        'ExternalNbchan','ExternalPnts','ExternalTrials','ExternalDataPrecision','ExternalByteOrder', ...
        'ExternalByteSizeValidated','ExternalElementCountValidated','ExternalDataSize','ExternalDataMessage', ...
        'PostSaveReloadChecked','PostSaveReloadStatus','PostSaveReloadMaxAbsDiff', ...
        'NonFlatChannelRatio','NearFlatChannelCount','NearFlatChannelRatio','FlatChannelOK', ...
        'InputXminSec','InputXminSecAvailable','InputXminSecInferredZero', ...
        'StartTimeSecFromFirstSample','EndTimeSecLastSampleFromFirstSample','EndTimeSecExclusiveFromFirstSample', ...
        'StartTimeSecEEGLAB','EndTimeSecLastSampleEEGLAB','EndTimeSecExclusiveEEGLAB', ...
        'SegmentTimeConvention','ErrorStack'};
    missingSummaryColumns = setdiff(requiredSummaryColumns, summaryTable.Properties.VariableNames, 'stable');
    if ~isempty(missingSummaryColumns)
        report.status = 'FAIL';
        report.messages{end+1} = sprintf('Summary table is missing required audit column(s): %s.', ...
            strjoin(missingSummaryColumns, ', '));
    end

    validStatus = {'qc_accepted','qc_flagged','qc_rejected_structural','error'};
    statusList = {results.status};
    for i = 1:numel(statusList)
        if ~ismember(statusList{i}, validStatus)
            report.status = 'FAIL';
            report.messages{end+1} = sprintf('%s has an unrecognized status: %s.', results(i).file, statusList{i});
        end
    end

    nErrors = sum(strcmp(statusList, 'error'));
    if nErrors > 0
        report.status = 'FAIL';
        report.messages{end+1} = sprintf('%d input file(s) produced runtime errors.', nErrors);
    end

    for i = 1:numel(results)
        r = results(i);
        isPolicyNoOutput = strcmp(r.selectionStatus, 'qc_policy_no_output');
        if logical(r.policyNoOutput) ~= isPolicyNoOutput
            report.status = 'FAIL';
            report.messages{end+1} = sprintf('%s has inconsistent PolicyNoOutput and SelectionStatus fields.', r.file);
        end
        if isPolicyNoOutput && ~strcmp(r.status, 'qc_rejected_structural')
            report.status = 'FAIL';
            report.messages{end+1} = sprintf('%s has qc_policy_no_output but main Status is not qc_rejected_structural.', r.file);
        end
        if isPolicyNoOutput && ~strcmp(r.qcTier, 'qc_policy_no_output')
            report.status = 'FAIL';
            report.messages{end+1} = sprintf('%s has qc_policy_no_output but QCTier is not qc_policy_no_output.', r.file);
        end
        if strcmp(r.loadMethod, 'direct_mat_fallback_failed')
            if ~r.directMatFallbackAttempted || ~strcmp(r.directMatFallbackStatus, 'failed') || strlength(string(r.directMatFallbackError)) == 0
                report.status = 'FAIL';
                report.messages{end+1} = sprintf('%s has direct_mat_fallback_failed without complete fallback-failure audit fields.', r.file);
            end
        end
        if r.externalDataLoaded && ~r.externalDataMaterializationAttempted
            report.status = 'FAIL';
            report.messages{end+1} = sprintf('%s reports ExternalDataLoaded=true although materialization was not attempted.', r.file);
        end
        if r.externalDataLoaded && r.externalDataAlreadyMaterialized
            report.status = 'FAIL';
            report.messages{end+1} = sprintf('%s has mutually inconsistent ExternalDataLoaded and ExternalDataAlreadyMaterialized flags.', r.file);
        end
        if r.externalDataAlreadyMaterialized && r.externalDataMaterializationAttempted
            report.status = 'FAIL';
            report.messages{end+1} = sprintf('%s reports already-materialized data but also attempted external materialization.', r.file);
        end
        if (strcmp(r.status, 'qc_accepted') || strcmp(r.status, 'qc_flagged')) && ...
                ~r.externalDataMaterializationAttempted && ~r.externalDataAlreadyMaterialized
            report.status = 'FAIL';
            report.messages{end+1} = sprintf('%s was saved without either already-materialized data audit or successful external materialization audit.', r.file);
        end
        if isfield(r, 'externalDataMaterializationAttempted') && r.externalDataMaterializationAttempted
            if r.externalDataLoaded
                if strlength(string(r.externalDataFile)) == 0 || exist(char(r.externalDataFile), 'file') ~= 2
                    report.status = 'FAIL';
                    report.messages{end+1} = sprintf('%s reports external data materialization but ExternalDataFile is missing or unreadable.', r.file);
                end
                if ~(isfinite(r.externalNbchan) && r.externalNbchan > 0 && r.externalNbchan == floor(r.externalNbchan) && ...
                        isfinite(r.externalPnts) && r.externalPnts > 0 && r.externalPnts == floor(r.externalPnts) && ...
                        isfinite(r.externalTrials) && r.externalTrials > 0 && r.externalTrials == floor(r.externalTrials) && ...
                        isfinite(r.externalExpectedElements) && r.externalExpectedElements > 0 && ...
                        r.externalExpectedElements == r.externalNbchan * r.externalPnts * r.externalTrials && ...
                        isfinite(r.externalExpectedBytes) && r.externalExpectedBytes > 0 && ...
                        isfinite(r.externalActualBytes) && r.externalActualBytes > 0 && ...
                        r.externalExpectedBytes == r.externalActualBytes && ...
                        isfinite(r.externalReadValues) && r.externalReadValues == r.externalExpectedElements && ...
                        strcmp(char(string(r.externalDataPrecision)), 'float32') && ...
                        strcmp(char(string(r.externalByteOrder)), 'ieee-le') && ...
                        r.externalByteSizeValidated && r.externalElementCountValidated)
                    report.status = 'FAIL';
                    report.messages{end+1} = sprintf('%s has inconsistent external .fdt audit dimension/byte/element fields.', r.file);
                end
            elseif strcmp(r.status, 'qc_accepted') || strcmp(r.status, 'qc_flagged')
                report.status = 'FAIL';
                report.messages{end+1} = sprintf('%s was saved even though external data materialization was attempted but not completed.', r.file);
            end
        end
        if strcmp(r.status, 'qc_accepted') || strcmp(r.status, 'qc_flagged')
            if exist(r.outputPath, 'file') ~= 2
                report.status = 'FAIL';
                report.messages{end+1} = sprintf('Missing output file: %s', r.outputPath);
            end
            if isfield(cfg, 'selfCheckReloadSavedSet') && cfg.selfCheckReloadSavedSet
                if ~r.postSaveReloadChecked || ~strcmp(r.postSaveReloadStatus, 'PASS')
                    report.status = 'FAIL';
                    report.messages{end+1} = sprintf('%s failed the post-save reload check.', r.file);
                end
            end
            if isfinite(r.srate)
                thisExpected = round(cfg.segmentLengthSec * r.srate);
                if r.segmentSamples ~= thisExpected
                    report.status = 'FAIL';
                    report.messages{end+1} = sprintf('%s segment sample count mismatch.', r.file);
                end
            end
            if ~(r.startSample >= 1 && r.endSample <= r.inputSamples && r.startSample <= r.endSample)
                report.status = 'FAIL';
                report.messages{end+1} = sprintf('%s selected sample bounds are invalid.', r.file);
            end
            if strcmp(r.status, 'qc_accepted') && ~r.passedAllFullQC
                report.status = 'FAIL';
                report.messages{end+1} = sprintf('%s marked QC-accepted but did not pass full QC.', r.file);
            end
            if strcmp(r.status, 'qc_flagged') && r.passedAllFullQC
                report.status = 'FAIL';
                report.messages{end+1} = sprintf('%s marked QC-flagged despite passing full QC.', r.file);
            end
        end
    end

    if isempty(report.messages)
        report.messages = {'Segment metadata, QC results, and required exports are internally consistent.'};
    end

    fprintf('%s========== Built-in self-check ==========%s', newline, newline);
    fprintf('Status: %s%s', report.status, newline);
    for i = 1:numel(report.messages)
        fprintf('  - %s%s', report.messages{i}, newline);
    end
    if ~isempty(report.optionalWarnings)
        fprintf('Optional summary artifact warning(s):%s', newline);
        for i = 1:numel(report.optionalWarnings)
            fprintf('  - %s%s', report.optionalWarnings{i}, newline);
        end
    end
end

function summaryTable = summarize_segment_extraction_results(results)
    n = numel(results);
    variableNames = {'Index','File','Status','QCTier','Reason','InputFile','OutputFile','LoadMethod','LoadFallbackReason', ...
        'DirectMatFallbackAttempted','DirectMatFallbackStatus','DirectMatFallbackError','InputChecksetStatus','InputChecksetError','EventMetadataDiscarded', ...
        'ExternalDataMaterializationAttempted','ExternalDataLoaded','ExternalDataAlreadyMaterialized','ExternalDataStatus', ...
        'ExternalDataFile','ExternalDataFileName','ExternalDataSourceField','ExternalDataCandidatePaths', ...
        'ExternalExpectedElements','ExternalExpectedBytes','ExternalActualBytes','ExternalReadValues', ...
        'ExternalNbchan','ExternalPnts','ExternalTrials','ExternalDataPrecision','ExternalByteOrder', ...
        'ExternalByteSizeValidated','ExternalElementCountValidated','ExternalDataSize','ExternalDataMessage', ...
        'Srate','Channels','InputSamples','InputDurationSec','SegmentSamples','SegmentDurationSec','StartSample','EndSample', ...
        'StartTimeSec','EndTimeSecLastSample','EndTimeSecExclusive','InputXminSec','InputXminSecAvailable','InputXminSecInferredZero', ...
        'StartTimeSecFromFirstSample','EndTimeSecLastSampleFromFirstSample','EndTimeSecExclusiveFromFirstSample', ...
        'StartTimeSecEEGLAB','EndTimeSecLastSampleEEGLAB','EndTimeSecExclusiveEEGLAB','SegmentTimeConvention', ...
        'CandidateFinalStartAppended','SelectedScore','SelectedPrescreenScore','NCandidatesTotal','NCandidatesPrescreenPassed', ...
        'NCandidatesPrescreenFlagged','NCandidatesFullQCEvaluated','NCandidatesFullQCPassed','PrescreenFlagged', ...
        'AmplitudePassRatio','AmplitudePeakAbs','AmplitudePTPPeak','VarianceWithin','KurtosisPassRatio','KurtosisDeviationMax', ...
        'NonFlatChannelRatio','NearFlatChannelCount','NearFlatChannelRatio','FlatChannelOK', ...
        'SpectralScore','SpectralPassRatio','GradientPassRatio','AmplitudeOK','VarianceOK','KurtosisOK','SpectralOK','GradientOK', ...
        'PassedAllFullQC','QualityFlagSummary','SelectionStatus','SelectionPolicy','SelectionRule','PolicyNoOutput','FailedCriteria','ProcessingTimeSec','PostSaveReloadChecked','PostSaveReloadStatus','PostSaveReloadMaxAbsDiff','ErrorStack'};
    variableTypes = {'double','string','string','string','string','string','string','string','string', ...
        'logical','string','string','string','string','logical', ...
        'logical','logical','logical','string','string','string','string','string', ...
        'double','double','double','double','double','double','double','string','string', ...
        'logical','logical','string','string', ...
        'double','double','double','double','double','double','double','double', ...
        'double','double','double','double','logical','logical','double','double','double','double','double','double','string', ...
        'logical','double','double','double','double','double','double','double','logical', ...
        'double','double','double','double','double','double','double','double','double','logical', ...
        'double','double','double','logical','logical','logical','logical','logical', ...
        'logical','string','string','string','string','logical','string','double','logical','string','double','string'};

    summaryTable = table('Size', [n numel(variableNames)], ...
        'VariableTypes', variableTypes, 'VariableNames', variableNames);

    for i = 1:n
        r = results(i);
        summaryTable.Index(i) = r.index;
        summaryTable.File(i) = string(r.file);
        summaryTable.Status(i) = string(r.status);
        summaryTable.QCTier(i) = string(r.qcTier);
        summaryTable.Reason(i) = string(r.reason);
        summaryTable.InputFile(i) = string(r.inputFile);
        summaryTable.OutputFile(i) = string(r.outputFile);
        summaryTable.LoadMethod(i) = string(r.loadMethod);
        summaryTable.LoadFallbackReason(i) = string(r.loadFallbackReason);
        summaryTable.DirectMatFallbackAttempted(i) = logical(r.directMatFallbackAttempted);
        summaryTable.DirectMatFallbackStatus(i) = string(r.directMatFallbackStatus);
        summaryTable.DirectMatFallbackError(i) = string(r.directMatFallbackError);
        summaryTable.InputChecksetStatus(i) = string(r.inputChecksetStatus);
        summaryTable.InputChecksetError(i) = string(r.inputChecksetError);
        summaryTable.EventMetadataDiscarded(i) = logical(r.eventMetadataDiscarded);
        summaryTable.ExternalDataMaterializationAttempted(i) = logical(r.externalDataMaterializationAttempted);
        summaryTable.ExternalDataLoaded(i) = logical(r.externalDataLoaded);
        summaryTable.ExternalDataAlreadyMaterialized(i) = logical(r.externalDataAlreadyMaterialized);
        summaryTable.ExternalDataStatus(i) = string(r.externalDataStatus);
        summaryTable.ExternalDataFile(i) = string(r.externalDataFile);
        summaryTable.ExternalDataFileName(i) = string(r.externalDataFileName);
        summaryTable.ExternalDataSourceField(i) = string(r.externalDataSourceField);
        summaryTable.ExternalDataCandidatePaths(i) = string(r.externalDataCandidatePaths);
        summaryTable.ExternalExpectedElements(i) = r.externalExpectedElements;
        summaryTable.ExternalExpectedBytes(i) = r.externalExpectedBytes;
        summaryTable.ExternalActualBytes(i) = r.externalActualBytes;
        summaryTable.ExternalReadValues(i) = r.externalReadValues;
        summaryTable.ExternalNbchan(i) = r.externalNbchan;
        summaryTable.ExternalPnts(i) = r.externalPnts;
        summaryTable.ExternalTrials(i) = r.externalTrials;
        summaryTable.ExternalDataPrecision(i) = string(r.externalDataPrecision);
        summaryTable.ExternalByteOrder(i) = string(r.externalByteOrder);
        summaryTable.ExternalByteSizeValidated(i) = logical(r.externalByteSizeValidated);
        summaryTable.ExternalElementCountValidated(i) = logical(r.externalElementCountValidated);
        summaryTable.ExternalDataSize(i) = string(r.externalDataSize);
        summaryTable.ExternalDataMessage(i) = string(r.externalDataMessage);
        summaryTable.Srate(i) = r.srate;
        summaryTable.Channels(i) = r.nbchan;
        summaryTable.InputSamples(i) = r.inputSamples;
        summaryTable.InputDurationSec(i) = r.inputDurationSec;
        summaryTable.SegmentSamples(i) = r.segmentSamples;
        summaryTable.SegmentDurationSec(i) = r.segmentDurationSec;
        summaryTable.StartSample(i) = r.startSample;
        summaryTable.EndSample(i) = r.endSample;
        summaryTable.StartTimeSec(i) = r.startTimeSec;
        summaryTable.EndTimeSecLastSample(i) = r.endTimeSecLastSample;
        summaryTable.EndTimeSecExclusive(i) = r.endTimeSecExclusive;
        summaryTable.InputXminSec(i) = r.inputXminSec;
        summaryTable.InputXminSecAvailable(i) = logical(r.inputXminSecAvailable);
        summaryTable.InputXminSecInferredZero(i) = logical(r.inputXminSecInferredZero);
        summaryTable.StartTimeSecFromFirstSample(i) = r.startTimeSecFromFirstSample;
        summaryTable.EndTimeSecLastSampleFromFirstSample(i) = r.endTimeSecLastSampleFromFirstSample;
        summaryTable.EndTimeSecExclusiveFromFirstSample(i) = r.endTimeSecExclusiveFromFirstSample;
        summaryTable.StartTimeSecEEGLAB(i) = r.startTimeSecEEGLAB;
        summaryTable.EndTimeSecLastSampleEEGLAB(i) = r.endTimeSecLastSampleEEGLAB;
        summaryTable.EndTimeSecExclusiveEEGLAB(i) = r.endTimeSecExclusiveEEGLAB;
        summaryTable.SegmentTimeConvention(i) = string(r.segmentTimeConvention);
        summaryTable.CandidateFinalStartAppended(i) = logical(r.candidateFinalStartAppended);
        summaryTable.SelectedScore(i) = r.selectedScore;
        summaryTable.SelectedPrescreenScore(i) = r.selectedPrescreenScore;
        summaryTable.NCandidatesTotal(i) = r.numCandidatesTotal;
        summaryTable.NCandidatesPrescreenPassed(i) = r.numCandidatesPrescreenPassed;
        summaryTable.NCandidatesPrescreenFlagged(i) = r.numCandidatesPrescreenFlagged;
        summaryTable.NCandidatesFullQCEvaluated(i) = r.numCandidatesFullQCEvaluated;
        summaryTable.NCandidatesFullQCPassed(i) = r.numCandidatesFullQCPassed;
        summaryTable.PrescreenFlagged(i) = logical(r.prescreenFlagged);
        summaryTable.AmplitudePassRatio(i) = r.amplitudePassRatio;
        summaryTable.AmplitudePeakAbs(i) = r.amplitudePeakAbs;
        summaryTable.AmplitudePTPPeak(i) = r.amplitudePTPPeak;
        summaryTable.VarianceWithin(i) = r.varianceWithin;
        summaryTable.KurtosisPassRatio(i) = r.kurtosisPassRatio;
        summaryTable.KurtosisDeviationMax(i) = r.kurtosisDeviationMax;
        summaryTable.NonFlatChannelRatio(i) = r.nonFlatChannelRatio;
        summaryTable.NearFlatChannelCount(i) = r.nearFlatChannelCount;
        summaryTable.NearFlatChannelRatio(i) = r.nearFlatChannelRatio;
        summaryTable.FlatChannelOK(i) = logical(r.flatChannelOK);
        summaryTable.SpectralScore(i) = r.spectralScore;
        summaryTable.SpectralPassRatio(i) = r.spectralPassRatio;
        summaryTable.GradientPassRatio(i) = r.gradientPassRatio;
        summaryTable.AmplitudeOK(i) = logical(r.amplitudeOK);
        summaryTable.VarianceOK(i) = logical(r.varianceOK);
        summaryTable.KurtosisOK(i) = logical(r.kurtosisOK);
        summaryTable.SpectralOK(i) = logical(r.spectralOK);
        summaryTable.GradientOK(i) = logical(r.gradientOK);
        summaryTable.PassedAllFullQC(i) = logical(r.passedAllFullQC);
        summaryTable.QCTier(i) = string(r.qcTier);
        summaryTable.QualityFlagSummary(i) = string(r.qualityFlagSummary);
        summaryTable.SelectionStatus(i) = string(r.selectionStatus);
        summaryTable.SelectionPolicy(i) = string(r.selectionPolicy);
        summaryTable.SelectionRule(i) = string(r.selectionRule);
        summaryTable.PolicyNoOutput(i) = logical(r.policyNoOutput);
        summaryTable.FailedCriteria(i) = string(r.failedCriteria);
        summaryTable.ProcessingTimeSec(i) = r.processingTimeSec;
        summaryTable.PostSaveReloadChecked(i) = logical(r.postSaveReloadChecked);
        summaryTable.PostSaveReloadStatus(i) = string(r.postSaveReloadStatus);
        summaryTable.PostSaveReloadMaxAbsDiff(i) = r.postSaveReloadMaxAbsDiff;
        summaryTable.ErrorStack(i) = string(r.errorStack);
    end
end

function report = write_summary_tables(T, csvFile, xlsxFile, cfg)
    if nargin < 4 || isempty(cfg)
        cfg = struct();
    end
    requireCsv = ~isfield(cfg, 'requireSummaryCsvFile') || logical(cfg.requireSummaryCsvFile);
    requireXlsx = ~isfield(cfg, 'requireSummaryXlsxFile') || logical(cfg.requireSummaryXlsxFile);

    report = struct();
    report.status = 'PASS';
    report.csvFile = csvFile;
    report.xlsxFile = xlsxFile;
    report.xlsxSheet = 'Seg90QC';
    report.csvRequired = requireCsv;
    report.xlsxRequired = requireXlsx;
    report.csvAttempted = false;
    report.xlsxAttempted = false;
    report.csvWritten = false;
    report.xlsxWritten = false;
    report.csvExists = false;
    report.xlsxExists = false;
    report.xlsxSheetChecked = false;
    report.xlsxSheetOK = false;
    report.csvError = '';
    report.xlsxError = '';
    report.messages = {};
    report.optionalWarnings = {};

    csvWriteCommandSucceeded = false;
    if ~isempty(csvFile)
        report.csvAttempted = true;
        try
            writetable(T, csvFile);
            csvWriteCommandSucceeded = true;
        catch ME
            report.csvError = ME.message;
            msg = sprintf('Could not write CSV summary: %s', ME.message);
            report = record_summary_write_problem(report, msg, requireCsv, 'EEGSegmentExtraction:CsvWriteFailed');
        end
        report.csvExists = exist(csvFile, 'file') == 2;
        report.csvWritten = csvWriteCommandSucceeded && report.csvExists;
        if csvWriteCommandSucceeded && ~report.csvExists
            msg = sprintf('CSV summary was not created after writetable: %s', csvFile);
            report = record_summary_write_problem(report, msg, requireCsv, 'EEGSegmentExtraction:CsvMissing');
        end
    elseif requireCsv
        report = record_summary_write_problem(report, 'Required CSV summary path is empty.', true, 'EEGSegmentExtraction:CsvPathMissing');
    end

    xlsxWriteCommandSucceeded = false;
    if ~isempty(xlsxFile)
        report.xlsxAttempted = true;
        try
            writetable(T, xlsxFile, 'FileType', 'spreadsheet', 'Sheet', report.xlsxSheet);
            xlsxWriteCommandSucceeded = true;
        catch ME1
            try
                writetable(T, xlsxFile, 'Sheet', report.xlsxSheet);
                xlsxWriteCommandSucceeded = true;
            catch ME2
                report.xlsxError = sprintf('FileType attempt: %s | Sheet-only attempt: %s', ME1.message, ME2.message);
                msg = sprintf('Could not write XLSX summary with sheet %s. %s', report.xlsxSheet, report.xlsxError);
                report = record_summary_write_problem(report, msg, requireXlsx, 'EEGSegmentExtraction:XlsxWriteFailed');
            end
        end
        report.xlsxExists = exist(xlsxFile, 'file') == 2;
        report.xlsxWritten = xlsxWriteCommandSucceeded && report.xlsxExists;
        if xlsxWriteCommandSucceeded && ~report.xlsxExists
            msg = sprintf('XLSX summary was not created after writetable: %s', xlsxFile);
            report = record_summary_write_problem(report, msg, requireXlsx, 'EEGSegmentExtraction:XlsxMissing');
        end
        if report.xlsxExists
            try
                if exist('sheetnames', 'file') == 2 || exist('sheetnames', 'builtin') == 5
                    sheetList = sheetnames(xlsxFile);
                    report.xlsxSheetChecked = true;
                    report.xlsxSheetOK = any(strcmp(string(sheetList), string(report.xlsxSheet)));
                    if ~report.xlsxSheetOK
                        msg = sprintf('XLSX summary does not contain required sheet %s: %s', report.xlsxSheet, xlsxFile);
                        report = record_summary_write_problem(report, msg, requireXlsx, 'EEGSegmentExtraction:XlsxSheetMissing');
                    end
                else
                    report.xlsxSheetChecked = false;
                    report.xlsxSheetOK = true;
                    report.messages{end+1} = 'XLSX file exists, but sheetnames() is unavailable; Seg90QC sheet verification was skipped.';
                end
            catch ME
                report.xlsxSheetChecked = false;
                report.xlsxSheetOK = true;
                report.messages{end+1} = sprintf('XLSX file exists, but sheet verification was skipped because sheetnames failed: %s', ME.message);
            end
        elseif ~xlsxWriteCommandSucceeded
        else
            msg = sprintf('XLSX summary does not exist on disk: %s', xlsxFile);
            report = record_summary_write_problem(report, msg, requireXlsx, 'EEGSegmentExtraction:XlsxMissing');
        end
    elseif requireXlsx
        report = record_summary_write_problem(report, 'Required XLSX summary path is empty.', true, 'EEGSegmentExtraction:XlsxPathMissing');
    end

    if isempty(report.messages) && isempty(report.optionalWarnings)
        report.messages = {'Summary CSV and XLSX files were written and verified according to cfg.requireSummaryCsvFile/cfg.requireSummaryXlsxFile.'};
    elseif isempty(report.messages) && strcmp(report.status, 'PASS')
        report.messages = {'Required summary file outputs are present; optional summary warnings, if any, are stored in optionalWarnings.'};
    end
end

function report = record_summary_write_problem(report, msg, isRequired, warningId)
    if nargin < 4 || isempty(warningId)
        warningId = 'EEGSegmentExtraction:SummaryWriteProblem';
    end
    if isRequired
        report.status = 'FAIL';
        report.messages{end+1} = msg;
        warning(warningId, '%s', msg);
    else
        report.optionalWarnings{end+1} = msg;
    end
end

function [xminSec, xminAvailable, xminInferredZero] = get_eeg_xmin_seconds(EEG, fileName)
    if nargin < 2 || isempty(fileName)
        fileName = '<unknown>';
    end
    xminSec = 0;
    xminAvailable = false;
    xminInferredZero = true;
    if isstruct(EEG) && isfield(EEG, 'xmin') && ~isempty(EEG.xmin)
        if ~(isnumeric(EEG.xmin) || islogical(EEG.xmin)) || ~isscalar(EEG.xmin) || ~isfinite(double(EEG.xmin))
            error('EEGSegmentExtraction:StructuralExclusion', ...
                '[%s] EEG.xmin must be a finite numeric/logical scalar when present.', fileName);
        end
        xminSec = double(EEG.xmin);
        xminAvailable = true;
        xminInferredZero = false;
    end
end

function x = get_finite_numeric_scalar_field(S, fieldName, defaultValue)
    if nargin < 3
        defaultValue = NaN;
    end
    x = defaultValue;
    if isstruct(S) && isfield(S, fieldName) && ~isempty(S.(fieldName)) && ...
            (isnumeric(S.(fieldName)) || islogical(S.(fieldName))) && ...
            isscalar(S.(fieldName)) && isfinite(double(S.(fieldName)))
        x = double(S.(fieldName));
    end
end

function x = require_positive_integer_scalar_field(S, fieldName, fileName, contextText)
    if nargin < 3 || isempty(fileName)
        fileName = '<unknown>';
    end
    if nargin < 4 || isempty(contextText)
        contextText = '.';
    end
    if ~isstruct(S) || ~isfield(S, fieldName) || isempty(S.(fieldName))
        error('EEGSegmentExtraction:StructuralExclusion', ...
            '[%s] EEG.%s is missing or empty; it must be a positive integer scalar%s', ...
            fileName, fieldName, contextText);
    end
    value = S.(fieldName);
    if ~(isnumeric(value) || islogical(value)) || ~isscalar(value) || ...
            ~isfinite(double(value)) || double(value) <= 0 || double(value) ~= floor(double(value))
        error('EEGSegmentExtraction:StructuralExclusion', ...
            '[%s] EEG.%s must be a positive integer scalar%s', ...
            fileName, fieldName, contextText);
    end
    x = double(value);
end

function result = initialize_extraction_result()
    result = struct();
    result.file = '';
    result.index = NaN;
    result.status = '';
    result.reason = '';
    result.inputFile = '';
    result.outputFile = '';
    result.outputPath = '';
    result.loadMethod = '';
    result.loadFallbackReason = '';
    result.directMatFallbackAttempted = false;
    result.directMatFallbackStatus = '';
    result.directMatFallbackError = '';
    result.inputChecksetStatus = '';
    result.inputChecksetError = '';
    result.eventMetadataDiscarded = false;
    result.externalDataMaterializationAttempted = false;
    result.externalDataLoaded = false;
    result.externalDataAlreadyMaterialized = false;
    result.externalDataStatus = '';
    result.externalDataFile = '';
    result.externalDataFileName = '';
    result.externalDataSourceField = '';
    result.externalDataCandidatePaths = '';
    result.externalExpectedElements = NaN;
    result.externalExpectedBytes = NaN;
    result.externalActualBytes = NaN;
    result.externalReadValues = NaN;
    result.externalNbchan = NaN;
    result.externalPnts = NaN;
    result.externalTrials = NaN;
    result.externalDataPrecision = '';
    result.externalByteOrder = '';
    result.externalByteSizeValidated = false;
    result.externalElementCountValidated = false;
    result.externalDataSize = '';
    result.externalDataMessage = '';
    result.srate = NaN;
    result.nbchan = NaN;
    result.inputSamples = NaN;
    result.inputDurationSec = NaN;
    result.segmentSamples = NaN;
    result.segmentDurationSec = NaN;
    result.startSample = NaN;
    result.endSample = NaN;
    result.startTimeSec = NaN;
    result.endTimeSec = NaN;
    result.endTimeSecLastSample = NaN;
    result.endTimeSecExclusive = NaN;
    result.inputXminSec = NaN;
    result.inputXminSecAvailable = false;
    result.inputXminSecInferredZero = false;
    result.startTimeSecFromFirstSample = NaN;
    result.endTimeSecLastSampleFromFirstSample = NaN;
    result.endTimeSecExclusiveFromFirstSample = NaN;
    result.startTimeSecEEGLAB = NaN;
    result.endTimeSecLastSampleEEGLAB = NaN;
    result.endTimeSecExclusiveEEGLAB = NaN;
    result.segmentTimeConvention = '';
    result.numCandidatesTotal = NaN;
    result.numCandidatesPrescreenPassed = NaN;
    result.numCandidatesPrescreenFlagged = NaN;
    result.numCandidatesFullQCEvaluated = NaN;
    result.numCandidatesFullQCPassed = NaN;
    result.candidateFinalStartAppended = false;
    result.prescreenFlagged = false;
    result.selectionStatus = '';
    result.selectionPolicy = '';
    result.policyNoOutput = false;
    result.qcTier = '';
    result.failedCriteria = '';
    result.qualityFlagSummary = '';
    result.selectionRule = '';
    result.selectedPrescreenScore = NaN;
    result.selectedScore = NaN;
    result.amplitudePassRatio = NaN;
    result.amplitudePeakAbs = NaN;
    result.amplitudePTPPeak = NaN;
    result.varianceWithin = NaN;
    result.kurtosisPassRatio = NaN;
    result.kurtosisDeviationMax = NaN;
    result.nonFlatChannelRatio = NaN;
    result.nearFlatChannelCount = NaN;
    result.nearFlatChannelRatio = NaN;
    result.flatChannelOK = false;
    result.spectralScore = NaN;
    result.spectralPassRatio = NaN;
    result.gradientPassRatio = NaN;
    result.amplitudeOK = false;
    result.varianceOK = false;
    result.kurtosisOK = false;
    result.spectralOK = false;
    result.gradientOK = false;
    result.passedAllFullQC = false;
    result.processingTimeSec = NaN;
    result.errorStack = '';
    result.postSaveReloadChecked = false;
    result.postSaveReloadStatus = '';
    result.postSaveReloadMaxAbsDiff = NaN;
end

function assert_positive_finite_scalar(x, name)
    if ~isnumeric(x) || ~isscalar(x) || ~isfinite(x) || x <= 0
        error('%s must be a positive finite scalar.', name);
    end
end

function assert_nonnegative_finite_scalar(x, name)
    if ~isnumeric(x) || ~isscalar(x) || ~isfinite(x) || x < 0
        error('%s must be a nonnegative finite scalar.', name);
    end
end

function assert_unit_interval_scalar(x, name)
    if ~isnumeric(x) || ~isscalar(x) || ~isfinite(x) || x < 0 || x > 1
        error('%s must be a finite scalar in [0, 1].', name);
    end
end

function tf = is_structural_rejection_exception(ME)
    if isprop(ME, 'identifier') && strcmp(ME.identifier, 'EEGSegmentExtraction:StructuralExclusion')
        tf = true;
        return;
    end
    msg = lower(string(ME.message));
    patterns = lower([ ...
        "Input .set file does not exist", ...
        "Direct MAT loading failed", ...
        "No EEGLAB EEG structure was found", ...
        "EEG.data is missing", ...
        "EEG.data is not materialized", ...
        "EEG.data must be", ...
        "EEG.trials must be 1", ...
        "EEG.trials must be present", ...
        "EEG.srate is missing", ...
        "EEG.xmin", ...
        "Sampling rate", ...
        "EEG.nbchan is inconsistent", ...
        "does not match expected channel count", ...
        "EEG.pnts is inconsistent", ...
        "EEG.pnts is missing or invalid", ...
        "EEG.nbchan is missing or invalid", ...
        "EEG.chanlocs.labels", ...
        "Duplicate channel labels", ...
        "Channel labels/order", ...
        "canonical montage", ...
        "afterFinalREST", ...
        "FinalMontageOK", ...
        "EEG.data contains NaN", ...
        "Data duration", ...
        "shorter than required", ...
        "External EEGLAB data file was not found", ...
        "unsafe Windows root-relative or drive-relative path", ...
        "unsafe root-relative path", ...
        "not a fully anchored absolute path", ...
        "Could not load external EEGLAB data file", ...
        "External data file contains", ...
        "External data file size", ...
        "External data expected element count", ...
        "must be a positive integer scalar", ...
        "Materialized external data size", ...
        "No structurally eligible", ...
        "No available 90-s candidate", ...
        "Stored band-pass metadata", ...
        "bandpass metadata is missing", ...
        "Stored reference metadata", ...
        "reference.type metadata is missing", ...
        "Preprocessing summary", ...
        "not listed in the preprocessing summary"]);
    tf = false;
    for k = 1:numel(patterns)
        if contains(msg, patterns(k))
            tf = true;
            return;
        end
    end
end

function s = format_exception_stack(stackInfo)
    if isempty(stackInfo)
        s = '';
        return;
    end
    lines = cell(numel(stackInfo), 1);
    for i = 1:numel(stackInfo)
        lines{i} = sprintf('%s | %s | line %d', stackInfo(i).file, stackInfo(i).name, stackInfo(i).line);
    end
    s = strjoin(lines, newline);
end

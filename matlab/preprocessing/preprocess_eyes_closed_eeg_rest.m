function summaryTable = preprocess_eyes_closed_eeg_rest(startSec, endSec)
% preprocess_eyes_closed_eeg_rest.m
% Batch preprocessing of continuous eyes-closed resting-state Neuroscan CNT EEG
% recordings: 1-40 Hz FIR filtering, 128 Hz resampling,
% wavelet/SOBI/ICA artifact attenuation, spherical interpolation, and REST reference.
% Dependencies: EEGLAB, firfilt, clean_rawdata, ICLabel, AAR/SOBI, Wavelet, REST.

% Use the full input only for eyes-closed recordings. Bounds are in seconds from sample one.
if nargin < 1, startSec = 0; end
if nargin < 2, endSec = Inf; end
validateattributes(startSec, {'numeric'}, {'scalar','real','nonnegative','finite'});
validateattributes(endSec, {'numeric'}, {'scalar','real','>',startSec});
priorRng = rng;
restoreRng = onCleanup(@() rng(priorRng));
cfg = struct();
cfg.inputDirectory = fullfile('data', 'raw_cnt');
cfg.outputDirectory = fullfile('data', 'preprocessed_set');
cfg.channelLocationFile = fullfile('resources', 'channel_locations_62ch.ced');
cfg.cntDataFormat = [];

cfg.expectedSamplingRateHz = 1000;
cfg.analysisSegmentStartSec = startSec;
cfg.analysisSegmentEndSec = endSec;
cfg.bandpassLowerCutoffHz = 1;
cfg.bandpassUpperCutoffHz = 40;
cfg.resamplingRateHz = 128;
cfg.firFilterOrder = [];
cfg.displayFilterResponse = 0;

cfg.useErpWaveletParameters = false;
cfg.waveletThresholdRule = 'Soft';

cfg.primaryChannelCriterion = 0.1;
cfg.secondaryChannelCriterion = 0.485;
cfg.maximumBadChannelFraction = 0.05;

cfg.sobiEigenvalueRatio = 1e6;
cfg.sobiFractalDimensionRange = [2 4];

cfg.iclabelMuscleProbabilityThreshold = 0.5;
cfg.maximumICRemovalFraction = 0.20;

cfg.randomSeedBase = 1;
cfg.useParallelProcessing = false;
cfg.maximumParallelWorkers = Inf;

cfg.maximumComponentQcSamples = 20000;
cfg.writeComponentQcFiles = true;
cfg.storeFullSobiSelectedTimecourses = false;
cfg.storeFullICCandidateTimecourses = false;

cfg.auxiliaryChannelTokens = upper(["M","M1","M2","A1","A2","REF","REFERENCE", ...
                                           "EOG","HEOG","VEOG","HEO","VEO","EYE", ...
                                           "EMG","ECG","EKG","EK", ...
                                           "TR","TRG","TRIGGER","STATUS","STI","STIM","EVENT","MARKER"]);

cfg.matlabPathSnapshot = path;
validate_execution_environment(cfg);
cfg.functionProvenance = collect_function_provenance();

referenceChannelLocations = readlocs(cfg.channelLocationFile);
referenceChannelLocations = remove_empty_channel_locations(referenceChannelLocations);
validate_reference_channel_locations(referenceChannelLocations);

if ~isfolder(cfg.outputDirectory), mkdir(cfg.outputDirectory); end
if cfg.writeComponentQcFiles
    cfg.componentQcDirectory = fullfile(cfg.outputDirectory, 'component_qc');
    if ~exist(cfg.componentQcDirectory, 'dir'); mkdir(cfg.componentQcDirectory); end
else
    cfg.componentQcDirectory = '';
end

cntFileInfo = dir(fullfile(cfg.inputDirectory, '*.cnt'));
if isempty(cntFileInfo)
    error('No CNT files were found in %s', cfg.inputDirectory);
end
cntFileNames = sort({cntFileInfo.name});
nRecordings = numel(cntFileNames);

results = repmat(initialize_preprocessing_result(), nRecordings, 1);
usePar = configure_parallel_execution(cfg, nRecordings);
fprintf('Processing %d files. Parallel execution: %d\n', nRecordings, usePar);

if usePar
    parfor iRecording = 1:nRecordings
        results(iRecording) = preprocess_eeg_recording(cfg, referenceChannelLocations, cntFileNames{iRecording}, iRecording, nRecordings);
    end
else
    for iRecording = 1:nRecordings
        results(iRecording) = preprocess_eeg_recording(cfg, referenceChannelLocations, cntFileNames{iRecording}, iRecording, nRecordings);
    end
end

summaryTable = summarize_preprocessing_results(results, cfg);
summaryFile     = fullfile(cfg.outputDirectory, 'preprocessing_qc_summary.mat');
summaryXlsxFile = fullfile(cfg.outputDirectory, 'preprocessing_qc_summary.xlsx');
summaryCsvFile  = fullfile(cfg.outputDirectory, 'preprocessing_qc_summary.csv');
qcSummaryProvenance = create_summary_metadata(summaryTable, summaryFile, summaryXlsxFile, summaryCsvFile);

save(summaryFile, 'results', 'cfg', 'summaryTable', 'summaryXlsxFile', ...
    'summaryCsvFile', 'qcSummaryProvenance', '-v7.3');
write_summary_csv(summaryTable, summaryCsvFile);
write_summary_xlsx(summaryTable, summaryXlsxFile);
qcSummaryProvenance.matExists  = exist(summaryFile, 'file') == 2;
qcSummaryProvenance.csvExists  = exist(summaryCsvFile, 'file') == 2;
qcSummaryProvenance.xlsxExists = exist(summaryXlsxFile, 'file') == 2;
save(summaryFile, 'results', 'cfg', 'summaryTable', 'summaryXlsxFile', ...
    'summaryCsvFile', 'qcSummaryProvenance', '-v7.3');
write_processing_error_log(results, fullfile(cfg.outputDirectory, 'error_log.txt'));
write_interpolation_records(results, cfg.outputDirectory);

processed = sum(strcmp({results.status}, 'processed'));
rejected  = sum(strcmp({results.status}, 'rejected'));
failed    = sum(strcmp({results.status}, 'error'));
fprintf('Completed: processed=%d, rejected=%d, error=%d, total=%d\n', processed, rejected, failed, nRecordings);
if failed > 0 || processed == 0
    error('EEGPreproc:IncompleteBatch', 'Review the preprocessing summary before continuing.');
end
end

function res = preprocess_eeg_recording(cfg, referenceChannelLocations, recordingFileName, iRecording, nRecordings)
    res = initialize_preprocessing_result();
    res.file = recordingFileName;
    res.index = iRecording;
    res.seed = derive_recording_seed(cfg.randomSeedBase, recordingFileName);

    try
        path(cfg.matlabPathSnapshot);
        verify_worker_function_paths(cfg.functionProvenance);
        res.functionProvenance = collect_function_provenance();
        rng(res.seed, 'twister');
        [~, recordingBaseName, ~] = fileparts(recordingFileName);

        fprintf('[%d/%d] %s\n', iRecording, nRecordings, recordingFileName);
        cntPath = fullfile(cfg.inputDirectory, recordingFileName);
        if isfield(cfg, 'cntDataFormat') && ~isempty(cfg.cntDataFormat)
            try
                EEG = pop_loadcnt(cntPath, 'dataformat', cfg.cntDataFormat);
            catch ME1
                issue_preprocessing_warning('EEGPreproc:CNTLoadAutoFormatRetry', ...
                    'pop_loadcnt with dataformat=%s failed for %s. Retrying pop_loadcnt(filePath). Reason: %s', ...
                    char(string(cfg.cntDataFormat)), recordingFileName, ME1.message);
                EEG = pop_loadcnt(cntPath);
            end
        else
            EEG = pop_loadcnt(cntPath);
        end
        EEG = eeg_checkset(EEG);

        res.srate = EEG.srate;
        if abs(EEG.srate - cfg.expectedSamplingRateHz) > 1
            issue_preprocessing_warning('EEGPreproc:UnexpectedSamplingRate', ...
                'Unexpected sampling rate %.3f Hz in %s.', EEG.srate, recordingFileName);
        end

        if EEG.trials ~= 1 || ~isreal(EEG.data) || any(~isfinite(EEG.data(:)))
            error('Expected one continuous recording with finite, real samples.');
        end
        res.nSamplesOriginal = size(EEG.data, 2);
        res.originalDurationSec = EEG.pnts / EEG.srate;
        [EEG, analysisSegmentQC] = select_analysis_time_interval(EEG, cfg);
        res.analysisSegmentQC = analysisSegmentQC;
        res.nSamplesAfterSegmentSelection = EEG.pnts;
        res.durationAfterSegmentSelectionSec = EEG.pnts / EEG.srate;

        [EEG, auxiliaryChannelLabels] = remove_auxiliary_channels(EEG, cfg.auxiliaryChannelTokens);
        res.auxiliaryChannelsRemoved = concatenate_text_labels(auxiliaryChannelLabels);

        [EEG, channelLocationQC] = assign_validated_channel_locations(EEG, referenceChannelLocations);
        assert_channel_montage_consistency(EEG, referenceChannelLocations, 'After initial canonical montage assignment');
        res.chanlocMatched = channelLocationQC.matched;
        res.chanlocReordered = channelLocationQC.reordered;
        res.nChannelsSelected = EEG.nbchan;
        interpolationReferenceLocations = EEG.chanlocs;

        if ~isa(EEG.data, 'double'); EEG.data = double(EEG.data); end
        [EEG, filterQC] = apply_fir_bandpass_filter(EEG, cfg);
        res.filterQC = filterQC;

        [EEG, resamplingQC] = resample_eeg_dataset(EEG, cfg);
        res.resamplingQC = resamplingQC;
        res.srateAfterResampling = EEG.srate;
        res.nSamplesAfterResampling = EEG.pnts;
        res.durationAfterResamplingSec = EEG.pnts / EEG.srate;

        labelsBeforeClean1 = string({EEG.chanlocs.labels});
        pntsBeforeClean1 = EEG.pnts;
        trialsBeforeClean1 = EEG.trials;
        cleanStage1Settings = struct('FlatlineCriterion', 3, ...
            'ChannelCriterion', cfg.primaryChannelCriterion, ...
            'LineNoiseCriterion', 'off', 'Highpass', 'off', ...
            'BurstCriterion', 'off', 'WindowCriterion', 'off', ...
            'BurstRejection', 'off', 'Distance', 'Euclidian');

        EEG = pop_clean_rawdata(EEG, 'FlatlineCriterion', 3, ...
            'ChannelCriterion', cfg.primaryChannelCriterion, 'LineNoiseCriterion', 'off', ...
            'Highpass', 'off', 'BurstCriterion', 'off', 'WindowCriterion', 'off', ...
            'BurstRejection', 'off', 'Distance', 'Euclidian');
        EEG = eeg_checkset(EEG);
        labelsAfterClean1 = string({EEG.chanlocs.labels});
        pntsAfterClean1 = EEG.pnts;
        trialsAfterClean1 = EEG.trials;
        if pntsAfterClean1 ~= pntsBeforeClean1 || trialsAfterClean1 ~= trialsBeforeClean1
            error('Stage-1 clean_rawdata changed the time axis despite Burst/Window rejection being off.');
        end
        badChStage1 = setdiff(labelsBeforeClean1, labelsAfterClean1, 'stable');

        [EEG, waveletQC] = apply_wavelet_artifact_attenuation(EEG, cfg);
        res.waveletQC = waveletQC;

        labelsBeforeClean2 = string({EEG.chanlocs.labels});
        pntsBeforeClean2 = EEG.pnts;
        trialsBeforeClean2 = EEG.trials;
        cleanStage2Settings = struct('FlatlineCriterion', 'off', ...
            'ChannelCriterion', cfg.secondaryChannelCriterion, ...
            'LineNoiseCriterion', 'off', 'Highpass', 'off', ...
            'BurstCriterion', 'off', 'WindowCriterion', 'off', ...
            'BurstRejection', 'off', 'Distance', 'Euclidian');

        EEG = pop_clean_rawdata(EEG, 'FlatlineCriterion', 'off', ...
            'ChannelCriterion', cfg.secondaryChannelCriterion, 'LineNoiseCriterion', 'off', ...
            'Highpass', 'off', 'BurstCriterion', 'off', 'WindowCriterion', 'off', ...
            'BurstRejection', 'off', 'Distance', 'Euclidian');
        EEG = eeg_checkset(EEG);
        labelsAfterClean2 = string({EEG.chanlocs.labels});
        pntsAfterClean2 = EEG.pnts;
        trialsAfterClean2 = EEG.trials;
        if pntsAfterClean2 ~= pntsBeforeClean2 || trialsAfterClean2 ~= trialsBeforeClean2
            error('Stage-2 clean_rawdata changed the time axis despite Burst/Window rejection being off.');
        end
        badChStage2 = setdiff(labelsBeforeClean2, labelsAfterClean2, 'stable');

        originalChannels  = string({interpolationReferenceLocations.labels});
        remainingChannels = string({EEG.chanlocs.labels});
        removedChannels = setdiff(originalChannels, remainingChannels, 'stable');

        cleanQC = assemble_channel_rejection_qc(cleanStage1Settings, cleanStage2Settings, ...
            labelsBeforeClean1, labelsAfterClean1, badChStage1, pntsBeforeClean1, pntsAfterClean1, trialsBeforeClean1, trialsAfterClean1, ...
            labelsBeforeClean2, labelsAfterClean2, badChStage2, pntsBeforeClean2, pntsAfterClean2, trialsBeforeClean2, trialsAfterClean2, ...
            originalChannels, remainingChannels, removedChannels);
        res.cleanQC = cleanQC;
        res.badChannelsRemoved = concatenate_text_labels(removedChannels);
        res.badChannelsRemovedStage1 = concatenate_text_labels(badChStage1);
        res.badChannelsRemovedStage2 = concatenate_text_labels(badChStage2);
        res.nBadChannelsRemoved = numel(removedChannels);
        res.nBadChannelsRemovedStage1 = numel(badChStage1);
        res.nBadChannelsRemovedStage2 = numel(badChStage2);
        res.percentGoodChannels = 100 * (numel(originalChannels) - numel(removedChannels)) / numel(originalChannels);

        if numel(removedChannels) > numel(interpolationReferenceLocations) * cfg.maximumBadChannelFraction
            res.status = 'rejected';
            res.reason = 'Rejected channel count exceeds the configured limit';
            return;
        end

        [EEG, sobiQC] = attenuate_artifacts_using_sobi_fractal_dimension(EEG, cfg);
        res.sobiQC = sobiQC;

        rankBeforeICA = estimate_numerical_rank(EEG.data);
        nbchanBeforeICA = EEG.nbchan;
        if rankBeforeICA < 2
            error('Insufficient signal rank for ICA after artifact attenuation.');
        end
        icaArgs = {'icatype', 'runica', 'extended', 1, 'rndreset', 'off', 'interrupt', 'off'};
        if rankBeforeICA < nbchanBeforeICA
            icaArgs = [icaArgs, {'pca', rankBeforeICA}];
        end
        EEG = pop_runica(EEG, icaArgs{:});
        EEG = eeg_checkset(EEG);

        EEG = pop_iclabel(EEG, 'default');
        [EEG, icaQC] = remove_muscle_independent_components(EEG, rankBeforeICA, nbchanBeforeICA, cfg);
        res.icaQC = icaQC;
        if isfield(icaQC, 'rankAfterICRemoval')
            res.rankAfterICRemoval = icaQC.rankAfterICRemoval;
        end
        EEG = remove_ica_decomposition_fields(EEG);

        montageQC = struct();
        montageQC.rankBeforeInterpolation = estimate_numerical_rank(EEG.data);
        res.rankBeforeInterpolation = montageQC.rankBeforeInterpolation;
        if ~isempty(removedChannels)
            EEG = pop_interp(EEG, interpolationReferenceLocations, 'spherical');
            EEG = eeg_checkset(EEG);
        end
        [EEG, montageQC.afterInterpolation] = restore_reference_channel_order( ...
            EEG, interpolationReferenceLocations, 'After bad-channel interpolation');
        montageQC.rankAfterInterpolation = montageQC.afterInterpolation.rank;
        res.rankAfterInterpolation = montageQC.rankAfterInterpolation;

        montageQC.rankBeforeFinalREST = estimate_numerical_rank(EEG.data);
        res.rankBeforeFinalREST = montageQC.rankBeforeFinalREST;
        EEG = ref_infinity(EEG);
        EEG = eeg_checkset(EEG);
        [EEG, montageQC.afterFinalREST] = restore_reference_channel_order( ...
            EEG, interpolationReferenceLocations, 'After final REST');
        montageQC.rankAfterFinalREST = montageQC.afterFinalREST.rank;
        res.rankAfterFinalREST = montageQC.rankAfterFinalREST;
        res.finalRank = montageQC.rankAfterFinalREST;
        res.finalReference = 'REST';
        res.montageQC = montageQC;
        res.finalMontageOK = montageQC.afterFinalREST.canonicalOrder;

        componentQcFile = write_component_qc_file(cfg, recordingBaseName, recordingFileName, res.seed, sobiQC, icaQC);
        res.componentQcFile = componentQcFile;
        if ~isempty(componentQcFile)
            sobiQC.componentQcFile = componentQcFile;
            icaQC.componentQcFile = componentQcFile;
        end
        sobiQcForDataset = externalize_component_qc(sobiQC, componentQcFile);
        icaQcForDataset  = externalize_component_qc(icaQC, componentQcFile);
        res.sobiQC = sobiQcForDataset;
        res.icaQC = icaQcForDataset;

        if ~isfield(EEG, 'etc') || isempty(EEG.etc); EEG.etc = struct(); end
        EEG.etc.preproc = struct('file', recordingFileName, 'seed', res.seed, ...
            'auxiliaryChannelsRemoved', {auxiliaryChannelLabels}, ...
            'badChannelsRemoved', {cellstr(removedChannels)}, ...
            'badChannelsRemovedStage1', {cellstr(badChStage1)}, ...
            'badChannelsRemovedStage2', {cellstr(badChStage2)}, ...
            'chanloc', channelLocationQC, 'analysisSegment', analysisSegmentQC, ...
            'clean', cleanQC, 'filter', filterQC, 'resampling', resamplingQC, ...
            'wavelet', waveletQC, 'sobi', sobiQcForDataset, 'ica', icaQcForDataset, ...
            'montage', montageQC, 'provenance', res.functionProvenance, ...
            'componentQcFile', componentQcFile);
        EEG.etc.reference = struct('type', 'REST', 'function', 'ref_infinity', 'channels', 'all');

        outname = [recordingBaseName, '.set'];
        pop_saveset(EEG, 'filename', outname, 'filepath', cfg.outputDirectory);

        res.status = 'processed';
        res.outputFile = outname;

    catch ME
        if strcmp(ME.identifier, 'EEGPreproc:InsufficientAnalysisSegment')
            res.status = 'rejected';
        else
            res.status = 'error';
        end
        res.reason = ME.message;
        res.errorStack = format_exception_stack(ME.stack);
        if ~isempty(res.componentQcFile) && ~exist(res.componentQcFile, 'file')
            res.componentQcFile = '';
        end
    end
end

% Use a half-open interval so adjacent windows do not share a sample.
function [EEG, qc] = select_analysis_time_interval(EEG, cfg)
    requestedStartSec = cfg.analysisSegmentStartSec;
    requestedEndSec = cfg.analysisSegmentEndSec;
    if requestedStartSec < 0
        error('Analysis segment start time must be non-negative.');
    end
    if isfinite(requestedEndSec) && requestedEndSec <= requestedStartSec
        error('Analysis segment end time must be greater than the start time.');
    end

    originalPnts = EEG.pnts;
    originalSrate = EEG.srate;
    if isfield(EEG, 'xmin') && ~isempty(EEG.xmin)
        originalStartSec = double(EEG.xmin);
    else
        originalStartSec = 0;
    end
    originalEndSec = originalStartSec + (originalPnts - 1) / originalSrate;

    startSample = ceil(requestedStartSec * originalSrate) + 1;
    if isfinite(requestedEndSec)
        endSample = ceil(requestedEndSec * originalSrate);
    else
        endSample = originalPnts;
    end
    if endSample > originalPnts || endSample - startSample + 1 < ceil(90 * originalSrate)
        error('EEGPreproc:InsufficientAnalysisSegment', ...
              'The selected eyes-closed interval must fit the recording and contain at least 90 s.');
    end

    selectedStartSec = originalStartSec + (startSample - 1) / originalSrate;
    selectedEndSec = originalStartSec + (endSample - 1) / originalSrate;
    EEG = pop_select(EEG, 'point', [startSample endSample]);
    EEG = eeg_checkset(EEG);

    qc = struct('requestedStartSec', requestedStartSec, ...
                'requestedEndSec', requestedEndSec, ...
                'originalStartSec', originalStartSec, ...
                'originalEndSec', originalEndSec, ...
                'originalPnts', originalPnts, ...
                'originalSrate', originalSrate, ...
                'startSample', startSample, ...
                'endSample', endSample, ...
                'selectedStartSec', selectedStartSec, ...
                'selectedEndSec', selectedEndSec, ...
                'selectedPnts', EEG.pnts, ...
                'selectedDurationSec', EEG.pnts / EEG.srate);
end

function [EEG, removedChannelLabels] = remove_auxiliary_channels(EEG, auxiliaryChannelTokens)
    labels = string({EEG.chanlocs.labels})';
    types = strings(numel(EEG.chanlocs), 1);
    if isfield(EEG.chanlocs, 'type')
        for k = 1:numel(EEG.chanlocs)
            if ~isempty(EEG.chanlocs(k).type)
                types(k) = string(EEG.chanlocs(k).type);
            end
        end
    end

    auxiliaryChannelTokens = upper(strtrim(string(auxiliaryChannelTokens(:)')));
    hasToken = @(tok) any(ismember(auxiliaryChannelTokens, upper(string(tok))));

    Ulabel = upper(strtrim(labels));
    Unorm = regexprep(Ulabel, '[^A-Z0-9]', '');
    Utype = regexprep(upper(strtrim(types)), '[^A-Z0-9]', '');
    isNonEEG = false(size(Ulabel));

    if hasToken(["EOG","HEOG","VEOG","HEO","VEO","EYE"])
        isNonEEG = isNonEEG | ismember(Utype, ["EOG","HEOG","VEOG","HEO","VEO","EYE"]) | ...
                   contains(Unorm, "EOG") | startsWith(Unorm, "HEOG") | ...
                   startsWith(Unorm, "VEOG") | startsWith(Unorm, "HEO") | ...
                   startsWith(Unorm, "VEO") | contains(Unorm, "EYE");
    end

    if hasToken(["M","M1","M2","A1","A2","REF","REFERENCE"])
        mastoidLabels = ["M","M1","M2","A1","A2"];
        refLabels = ["REF","REFERENCE"];
        isNonEEG = isNonEEG | ismember(Unorm, [mastoidLabels, refLabels]) | ...
                   contains(Unorm, "MASTOID") | ismember(Utype, [mastoidLabels, refLabels, "MASTOID"]);
    end

    if hasToken("EMG")
        isNonEEG = isNonEEG | Utype == "EMG" | contains(Unorm, "EMG") | ...
                   contains(Unorm, "ZYG") | contains(Unorm, "MASSETER") | ...
                   contains(Unorm, "SCM") | contains(Unorm, "TEMPORALIS");
    end

    if hasToken(["ECG","EKG","EK"])
        isNonEEG = isNonEEG | ismember(Utype, ["ECG","EKG","EK"]) | ...
                   contains(Unorm, "ECG") | contains(Unorm, "EKG") | startsWith(Unorm, "EK");
    end

    if hasToken(["TR","TRG","TRIGGER","STATUS","STI","STIM","EVENT","MARKER"])
        trigLabels = ["TR","TRG","TRIGGER","STATUS","STI","STIM","EVENT","MARKER"];
        isNonEEG = isNonEEG | ismember(Utype, trigLabels) | ismember(Unorm, trigLabels) | ...
                   startsWith(Unorm, "TR") | contains(Unorm, "TRG") | ...
                   contains(Unorm, "TRIGGER") | contains(Unorm, "STATUS") | ...
                   contains(Unorm, "STIM") | contains(Unorm, "EVENT") | contains(Unorm, "MARKER");
    end

    removedChannelLabels = cellstr(labels(isNonEEG));
    if any(isNonEEG)
        EEG = pop_select(EEG, 'nochannel', find(isNonEEG));
        EEG = eeg_checkset(EEG);
    end
end

function [EEG, qc] = assign_validated_channel_locations(EEG, referenceChannelLocations)
    dataLabels = normalize_channel_labels({EEG.chanlocs.labels});
    refLabels  = normalize_channel_labels({referenceChannelLocations.labels});

    if EEG.nbchan ~= numel(referenceChannelLocations)
        error('Channel count mismatch after auxiliary-channel removal: EEG.nbchan=%d, reference=%d.', EEG.nbchan, numel(referenceChannelLocations));
    end
    if numel(unique(dataLabels)) ~= numel(dataLabels)
        error('Duplicate EEG channel labels detected after normalization.');
    end
    if numel(unique(refLabels)) ~= numel(refLabels)
        error('Duplicate reference channel labels detected after normalization.');
    end

    [tfData, ~] = ismember(dataLabels, refLabels);
    [tfRef, idxDataForRef] = ismember(refLabels, dataLabels);
    if ~all(tfData)
        error('EEG labels not present in reference montage: %s.', char(strjoin(dataLabels(~tfData), ', ')));
    end
    if ~all(tfRef)
        error('Reference labels missing in EEG data: %s.', char(strjoin(refLabels(~tfRef), ', ')));
    end

    reordered = ~all(idxDataForRef(:)' == 1:numel(idxDataForRef));
    if reordered
        EEG = pop_select(EEG, 'channel', idxDataForRef);
        EEG = eeg_checkset(EEG);
    end
    EEG.chanlocs = referenceChannelLocations;
    EEG = eeg_checkset(EEG);

    qc = struct('matched', true, 'reordered', reordered, ...
                'dataLabelsOriginal', {cellstr(dataLabels)}, ...
                'referenceLabels', {cellstr(refLabels)}, ...
                'appliedReferenceOrder', {cellstr(string({EEG.chanlocs.labels}))});
end

function labels = normalize_channel_labels(labelsIn)
    labels = upper(strtrim(string(labelsIn)));
    labels = regexprep(labels, '[^A-Z0-9]', '');
end

function [EEG, qc] = apply_fir_bandpass_filter(EEG, cfg)
    if ~isa(EEG.data, 'double')
        EEG.data = double(EEG.data);
    end

    if cfg.bandpassUpperCutoffHz >= EEG.srate / 2
        error('Low-pass cutoff %.3f Hz must be below Nyquist frequency %.3f Hz.', ...
              cfg.bandpassUpperCutoffHz, EEG.srate / 2);
    end
    if cfg.bandpassLowerCutoffHz <= 0 || cfg.bandpassLowerCutoffHz >= cfg.bandpassUpperCutoffHz
        error('Invalid band-pass range: high-pass %.3f Hz, low-pass %.3f Hz.', ...
              cfg.bandpassLowerCutoffHz, cfg.bandpassUpperCutoffHz);
    end

    preFilter = EEG.data;
    srateAtFiltering = EEG.srate;

    filterArgs = {'locutoff', cfg.bandpassLowerCutoffHz, ...
                  'hicutoff', cfg.bandpassUpperCutoffHz, ...
                  'revfilt', 0, ...
                  'plotfreqz', cfg.displayFilterResponse};
    if isfield(cfg, 'firFilterOrder') && ~isempty(cfg.firFilterOrder)
        filterArgs = [filterArgs, {'filtorder', cfg.firFilterOrder}];
    end

    try
        [EEG, filterCommand, b] = pop_eegfiltnew(EEG, filterArgs{:});
    catch ME
        error('pop_eegfiltnew failed for %.3f-%.3f Hz FIR band-pass filtering: %s', ...
              cfg.bandpassLowerCutoffHz, cfg.bandpassUpperCutoffHz, ME.message);
    end
    EEG = eeg_checkset(EEG);

    if isempty(b)
        nTaps = NaN;
        filterOrderApplied = NaN;
        coefficientsStored = false;
    else
        b = double(b(:)');
        nTaps = numel(b);
        filterOrderApplied = nTaps - 1;
        coefficientsStored = true;
    end

    qc = struct('filterType', 'FIR', ...
                'implementation', 'pop_eegfiltnew', ...
                'bandpass', [cfg.bandpassLowerCutoffHz cfg.bandpassUpperCutoffHz], ...
                'srateAtFiltering', srateAtFiltering, ...
                'filterOrderRequested', cfg.firFilterOrder, ...
                'filterOrderApplied', filterOrderApplied, ...
                'nTaps', nTaps, ...
                'coefficientsStored', coefficientsStored, ...
                'plotFreqz', cfg.displayFilterResponse, ...
                'command', filterCommand, ...
                'bandpassRAll', compute_global_correlation(preFilter, EEG.data), ...
                'matlabVersion', version, ...
                'matlabRelease', version('-release'));
    if coefficientsStored
        qc.coefficients = b;
    end
end

function [EEG, qc] = resample_eeg_dataset(EEG, cfg)
    qc = struct('originalSrate', EEG.srate, ...
                'targetSrate', cfg.resamplingRateHz, ...
                'targetNyquistHz', cfg.resamplingRateHz / 2, ...
                'bandLimitedBeforeResampleHz', cfg.bandpassUpperCutoffHz, ...
                'originalPnts', EEG.pnts, ...
                'applied', false, ...
                'implementation', 'pop_resample');
    if abs(EEG.srate - cfg.resamplingRateHz) > 1e-6
        EEG = pop_resample(EEG, cfg.resamplingRateHz);
        EEG = eeg_checkset(EEG);
        qc.applied = true;
    end
    qc.finalSrate = EEG.srate;
    qc.finalPnts = EEG.pnts;
    qc.finalDurationSec = EEG.pnts / EEG.srate;
end

function [EEG, qc] = apply_wavelet_artifact_attenuation(EEG, cfg)
    if ~isa(EEG.data, 'double'); EEG.data = double(EEG.data); end

    if cfg.useErpWaveletParameters
        wavFam = 'coif4';
        if EEG.srate > 500; wavLvl = 11; elseif EEG.srate > 250; wavLvl = 10; else; wavLvl = 9; end
    else
        wavFam = 'bior4.4';
        if EEG.srate > 500; wavLvl = 10; elseif EEG.srate > 250; wavLvl = 9; else; wavLvl = 8; end
    end

    % Reconstruct large wavelet coefficients as the artifact estimate and retain the residual.
    preWave = EEG.data;
    artifacts2D = wdenoise(preWave.', wavLvl, ...
        'Wavelet', wavFam, 'DenoisingMethod', 'Bayes', ...
        'ThresholdRule', cfg.waveletThresholdRule, 'NoiseEstimate', 'LevelDependent');
    EEG.data = preWave - artifacts2D.';

    channelLabels = cellstr(string({EEG.chanlocs.labels}));
    qc = struct('family', wavFam, 'level', wavLvl, ...
                'thresholdRule', cfg.waveletThresholdRule, ...
                'denoisingMethod', 'Bayes', 'noiseEstimate', 'LevelDependent', ...
                'channelLabels', {channelLabels});
    qc.varRetainedPct = 100 * compute_global_variance(EEG.data) / max(compute_global_variance(preWave), eps);
    qc.rAll = compute_global_correlation(preWave, EEG.data);
    [qc.rByChannel, qc.varRetainedPctByChannel] = compute_channelwise_wavelet_qc(preWave, EEG.data);
    qc.channelWise = struct('labels', {channelLabels}, ...
                            'r', qc.rByChannel(:)', ...
                            'varRetainedPct', qc.varRetainedPctByChannel(:)');
end

function [EEG, qc] = attenuate_artifacts_using_sobi_fractal_dimension(EEG, cfg)
    eigratio = cfg.sobiEigenvalueRatio;
    fdRange = cfg.sobiFractalDimensionRange;
    fdMethod = 'sevcik_mean';

    X = reshape(double(EEG.data), EEG.nbchan, EEG.pnts * EEG.trials);
    Xmean = mean(X, 2);
    Xc = X - Xmean;
    rankPre = estimate_numerical_rank(Xc);

    nCorr = min(100, floor(size(Xc, 2) / 3));
    sobiOpt = struct('eigratio', eigratio, 'nbcorr', nCorr);

    W = real(sobi_ifc(Xc, sobiOpt));
    if isempty(W); error('sobi_ifc returned an empty separation matrix.'); end
    A = pinv(W);
    Y = W * Xc;
    if any(~isfinite(Y), 'all')
        error('SOBI produced non-finite component activations.');
    end

    [idx, sortedIdx] = eog_fd(Y, struct('range', fdRange, 'method', fdMethod));
    idx = idx(:)';
    sortedIdx = sortedIdx(:)';
    fdWin = floor(0.1 * size(Y, 2));
    fdShift = fdWin;
    fdOpt = struct('method', fdMethod, 'wl', fdWin, 'ws', fdShift);
    fdScores = zeros(size(Y, 1), 1);
    for ic = 1:size(Y, 1)
        fdScores(ic) = fd(Y(ic, :), fdOpt);
    end

    artifactHat = real(A(:, idx) * Y(idx, :));
    XcleanC = Xc - artifactHat;
    EEG.data = reshape(XcleanC + Xmean, size(EEG.data));

    removedByComponent = zeros(numel(idx), 1);
    for k = 1:numel(idx)
        thisHat = real(A(:, idx(k)) * Y(idx(k), :));
        removedByComponent(k) = compute_global_variance(thisHat);
    end
    ds = compute_qc_decimation_factor(size(Y, 2), cfg.maximumComponentQcSamples);
    sampleIdx = 1:ds:size(Y, 2);
    selectedYDec = single(Y(idx, sampleIdx));

    componentQc = struct();
    componentQc.channelLabels = cellstr(string({EEG.chanlocs.labels}));
    componentQc.mixingSelected = A(:, idx);
    componentQc.selectedTimecoursesDecimated = selectedYDec;
    componentQc.timecourseDecimationFactor = ds;
    componentQc.timecourseSampleIndices = int32(sampleIdx);
    componentQc.selectedComponentRMS = sqrt(mean(Y(idx, :).^2, 2))';
    componentQc.meanRemovedAbsByChannel = mean(abs(artifactHat), 2)';
    componentQc.removedVarianceByChannel = var(double(artifactHat), 0, 2)';
    componentQc.fdScores = fdScores(:)';
    componentQc.sortedComponentsByFD = sortedIdx;
    if isfield(cfg, 'storeFullSobiSelectedTimecourses') && cfg.storeFullSobiSelectedTimecourses
        componentQc.selectedTimecoursesFull = single(Y(idx, :));
    end

    qc = struct('algorithm', 'sobi_ifc + eog_fd full-window wrapper', ...
                'criterion', 'eog_fd', ...
                'fullWindow', true, ...
                'windowLengthSamples', size(Xc, 2), ...
                'windowShiftSamples', size(Xc, 2), ...
                'centeredBeforeSOBI', true, ...
                'eogReferenceUsed', false, ...
                'fdMethod', fdMethod, ...
                'fdWindowLengthSamples', fdWin, ...
                'fdWindowShiftSamples', fdShift, ...
                'sobiNbcorr', nCorr, ...
                'eigratio', eigratio, 'eogFdRange', fdRange, ...
                'nSobiComponents', size(W, 1), ...
                'selectedComponents', idx, 'nSelected', numel(idx), ...
                'sortedComponentsByFD', sortedIdx, 'fdScores', fdScores(:)', ...
                'rankPre', rankPre, 'rankPost', estimate_numerical_rank(XcleanC), ...
                'rankRemovedSignal', estimate_numerical_rank(artifactHat), ...
                'removedSignalVariance', compute_global_variance(artifactHat), ...
                'removedVarianceByComponent', removedByComponent(:)', ...
                'componentQc', componentQc);
    qc.rankDrop = qc.rankPre - qc.rankPost;
end

function [EEG, qc] = remove_muscle_independent_components(EEG, rankBeforeICA, nbchanBeforeICA, cfg)
    if ~isfield(EEG, 'etc') || ~isfield(EEG.etc, 'ic_classification') || ...
            ~isfield(EEG.etc.ic_classification, 'ICLabel')
        error('ICLabel classification results are missing from EEG.etc.ic_classification.ICLabel.');
    end

    iclabel = EEG.etc.ic_classification.ICLabel;
    if ~isfield(iclabel, 'classifications') || ~isfield(iclabel, 'classes')
        error('ICLabel output must contain both classifications and classes fields.');
    end

    P = iclabel.classifications;
    cls = strtrim(string(iclabel.classes));
    brainCol = find(strcmpi(cls, "Brain"), 1);
    muscleCol = find(strcmpi(cls, "Muscle"), 1);
    if isempty(brainCol) || isempty(muscleCol)
        error('ICLabel class labels do not contain both Brain and Muscle classes.');
    end
    if size(P, 2) ~= numel(cls)
        error('ICLabel probability matrix has %d columns but %d class labels were provided.', size(P, 2), numel(cls));
    end

    nIC = size(EEG.icaweights, 1);
    if size(P, 1) ~= nIC
        error('ICLabel probability matrix has %d rows but ICA contains %d components.', size(P, 1), nIC);
    end

    if ~isreal(P) || any(~isfinite(P) | P < 0 | P > 1, 'all') || any(abs(sum(P,2) - 1) > 1e-4)
        error('ICLabel must provide finite normalized component probabilities.');
    end
    pBrain = P(:, brainCol);
    pMuscle = P(:, muscleCol);

    if ~isfield(EEG, 'icaact') || isempty(EEG.icaact)
        EEG.icaact = (EEG.icaweights * EEG.icasphere) * reshape(double(EEG.data), EEG.nbchan, []);
    end
    S = reshape(double(EEG.icaact), nIC, []);
    A = double(EEG.icawinv);

    bpVar = max(mean(A.^2, 1)' .* mean(S.^2, 2) - (mean(A, 1)' .* mean(S, 2)).^2, 0);
    idxCand = find(pMuscle >= cfg.iclabelMuscleProbabilityThreshold);
    score = pMuscle .* sqrt(bpVar) .* (1 - pBrain);

    if ~isempty(idxCand)
        C = sortrows([idxCand, score(idxCand), pBrain(idxCand)], [-2 3]);
        idxSorted = C(:, 1);
    else
        idxSorted = [];
    end

    maxRemove = floor(nIC * cfg.maximumICRemovalFraction);
    rmList = idxSorted(1:min(maxRemove, numel(idxSorted)));

    ds = compute_qc_decimation_factor(size(S, 2), cfg.maximumComponentQcSamples);
    sampleIdx = 1:ds:size(S, 2);
    componentQc = struct();
    componentQc.channelLabels = cellstr(string({EEG.chanlocs.labels}));
    componentQc.timecourseDecimationFactor = ds;
    componentQc.timecourseSampleIndices = int32(sampleIdx);
    componentQc.muscleCandidateMaps = A(:, idxCand);
    componentQc.muscleCandidateActivationsDecimated = single(S(idxCand, sampleIdx));
    componentQc.removedICMaps = A(:, rmList);
    componentQc.removedICActivationsDecimated = single(S(rmList, sampleIdx));
    componentQc.removedICLabelProbabilities = P(rmList, :);
    componentQc.candidateICLabelProbabilities = P(idxCand, :);
    componentQc.iclabelClasses = cellstr(cls);
    componentQc.iclabelBrainColumn = brainCol;
    componentQc.iclabelMuscleColumn = muscleCol;
    if isfield(cfg, 'storeFullICCandidateTimecourses') && cfg.storeFullICCandidateTimecourses
        componentQc.muscleCandidateActivationsFull = single(S(idxCand, :));
    end

    qc = struct('rankBeforeICA', rankBeforeICA, 'nbchanBeforeICA', nbchanBeforeICA, ...
                'nIC', nIC, 'rankReductionDetectedByRunica', nIC < nbchanBeforeICA, ...
                'iclabelClasses', {cellstr(cls)}, ...
                'iclabelClassOrderValidated', true, ...
                'iclabelBrainColumn', brainCol, ...
                'iclabelMuscleColumn', muscleCol, ...
                'iclabelProbabilities', P, 'muscleCandidates', idxCand(:)', ...
                'autoRemovalCriterion', 'Muscle probability only', ...
                'autoRemovalClass', 'Muscle', ...
                'muscleThreshold', cfg.iclabelMuscleProbabilityThreshold, ...
                'score', score(:)', 'backProjectedVariance', bpVar(:)', ...
                'maxRemove', maxRemove, 'removedICs', rmList(:)', ...
                'nRemovedICs', numel(rmList), 'componentQc', componentQc);

    if ~isempty(rmList)
        EEG = pop_subcomp(EEG, rmList, 0);
        EEG = eeg_checkset(EEG);
    end
    qc.rankAfterICRemoval = estimate_numerical_rank(EEG.data);
    qc.rankDropICRemoval = qc.rankBeforeICA - qc.rankAfterICRemoval;
end

function EEG = remove_ica_decomposition_fields(EEG)
    fieldsToClear = {'icaact','icaweights','icasphere','icawinv','icachansind'};
    for k = 1:numel(fieldsToClear)
        if isfield(EEG, fieldsToClear{k})
            EEG.(fieldsToClear{k}) = [];
        end
    end
    if isfield(EEG, 'etc') && isfield(EEG.etc, 'ic_classification')
        EEG.etc = rmfield(EEG.etc, 'ic_classification');
    end
end

function qc = externalize_component_qc(qc, componentQcFile)
    if nargin < 2 || isempty(componentQcFile)
        componentQcFile = '';
    end
    if ~isfield(qc, 'componentQc')
        return;
    end

    componentQcSummary = struct();
    componentQcSummary.availableInExternalFile = ~isempty(componentQcFile) && exist(componentQcFile, 'file') == 2;
    componentQcSummary.componentQcRetainedInStruct = ~componentQcSummary.availableInExternalFile;
    if isfield(qc.componentQc, 'timecourseDecimationFactor')
        componentQcSummary.timecourseDecimationFactor = qc.componentQc.timecourseDecimationFactor;
    end
    if isfield(qc.componentQc, 'timecourseSampleIndices')
        componentQcSummary.nDecimatedSamples = numel(qc.componentQc.timecourseSampleIndices);
    end

    if componentQcSummary.availableInExternalFile
        componentQcSummary.externalFile = componentQcFile;
        qc.componentQcSummary = componentQcSummary;
        qc = rmfield(qc, 'componentQc');
    else
        componentQcSummary.externalFile = '';
        componentQcSummary.note = 'Component-level QC was retained in the in-memory QC structure because no external QC file was available.';
        qc.componentQcSummary = componentQcSummary;
    end
end

function cleanQC = assemble_channel_rejection_qc(settings1, settings2, labelsBefore1, labelsAfter1, bad1, pntsBefore1, pntsAfter1, trialsBefore1, trialsAfter1, labelsBefore2, labelsAfter2, bad2, pntsBefore2, pntsAfter2, trialsBefore2, trialsAfter2, originalChannels, remainingChannels, removedChannels)
    cleanQC = struct();
    cleanQC.stage1 = struct('settings', settings1, ...
        'labelsBefore', {cellstr(labelsBefore1)}, ...
        'labelsAfter', {cellstr(labelsAfter1)}, ...
        'removedChannels', {cellstr(bad1)}, ...
        'nRemoved', numel(bad1), ...
        'pntsBefore', pntsBefore1, 'pntsAfter', pntsAfter1, ...
        'trialsBefore', trialsBefore1, 'trialsAfter', trialsAfter1, ...
        'timeAxisPreserved', (pntsBefore1 == pntsAfter1) && (trialsBefore1 == trialsAfter1));
    cleanQC.stage2 = struct('settings', settings2, ...
        'labelsBefore', {cellstr(labelsBefore2)}, ...
        'labelsAfter', {cellstr(labelsAfter2)}, ...
        'removedChannels', {cellstr(bad2)}, ...
        'nRemoved', numel(bad2), ...
        'pntsBefore', pntsBefore2, 'pntsAfter', pntsAfter2, ...
        'trialsBefore', trialsBefore2, 'trialsAfter', trialsAfter2, ...
        'timeAxisPreserved', (pntsBefore2 == pntsAfter2) && (trialsBefore2 == trialsAfter2));
    cleanQC.allRemovedChannels = cellstr(removedChannels);
    cleanQC.nAllRemoved = numel(removedChannels);
    cleanQC.originalChannels = cellstr(originalChannels);
    cleanQC.remainingChannels = cellstr(remainingChannels);
    cleanQC.percentGoodChannels = 100 * (numel(originalChannels) - numel(removedChannels)) / numel(originalChannels);
    cleanQC.noASRBurstCorrection = true;
    cleanQC.noTimeWindowRejection = true;
    cleanQC.timeAxisPreserved = cleanQC.stage1.timeAxisPreserved && cleanQC.stage2.timeAxisPreserved;
end

function [EEG, qc] = restore_reference_channel_order(EEG, referenceChannelLocations, stageName)
    dataLabels = normalize_channel_labels({EEG.chanlocs.labels});
    refLabels  = normalize_channel_labels({referenceChannelLocations.labels});

    if numel(unique(dataLabels)) ~= numel(dataLabels)
        error('%s: duplicate EEG labels after normalization.', stageName);
    end
    if EEG.nbchan ~= numel(referenceChannelLocations)
        error('%s: expected %d channels, found %d.', stageName, numel(referenceChannelLocations), EEG.nbchan);
    end

    [tfRef, idxDataForRef] = ismember(refLabels, dataLabels);
    [tfData, ~] = ismember(dataLabels, refLabels);
    if ~all(tfRef)
        error('%s: reference labels missing in EEG data: %s.', stageName, char(strjoin(refLabels(~tfRef), ', ')));
    end
    if ~all(tfData)
        error('%s: EEG contains non-reference labels: %s.', stageName, char(strjoin(dataLabels(~tfData), ', ')));
    end

    reordered = ~all(idxDataForRef(:)' == 1:numel(idxDataForRef));
    if reordered
        EEG = pop_select(EEG, 'channel', idxDataForRef);
        EEG = eeg_checkset(EEG);
    end
    EEG.chanlocs = referenceChannelLocations;
    EEG = eeg_checkset(EEG);
    assert_channel_montage_consistency(EEG, referenceChannelLocations, stageName);

    qc = struct('stage', stageName, 'canonicalOrder', true, ...
        'reorderedToCanonical', reordered, 'nChannels', EEG.nbchan, ...
        'rank', estimate_numerical_rank(EEG.data), ...
        'labels', {cellstr(string({EEG.chanlocs.labels}))});
end

function assert_channel_montage_consistency(EEG, referenceChannelLocations, stageName)
    eegLabels = normalize_channel_labels({EEG.chanlocs.labels});
    refLabels = normalize_channel_labels({referenceChannelLocations.labels});
    if EEG.nbchan ~= numel(referenceChannelLocations)
        error('%s: expected %d channels, found %d.', stageName, numel(referenceChannelLocations), EEG.nbchan);
    end
    if ~all(eegLabels(:)' == refLabels(:)')
        error('%s: EEG channel order does not match canonical reference order.', stageName);
    end
end

function componentQcFile = write_component_qc_file(cfg, recordingBaseName, recordingFileName, seed, sobiQC, icaQC)
    componentQcFile = '';
    if ~isfield(cfg, 'writeComponentQcFiles') || ~cfg.writeComponentQcFiles
        return;
    end
    if ~isfield(cfg, 'componentQcDirectory') || isempty(cfg.componentQcDirectory)
        return;
    end
    if ~exist(cfg.componentQcDirectory, 'dir'); mkdir(cfg.componentQcDirectory); end

    componentQc = struct();
    componentQc.file = recordingFileName;
    componentQc.seed = seed;
    componentQc.created = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
    componentQc.description = ['Component-level quality-control data for SOBI/fractal-dimension ' ...
        'attenuation and ICLabel-based muscle component rejection.'];
    componentQc.sobi = sobiQC;
    componentQc.ica = icaQC;

    componentQcFile = fullfile(cfg.componentQcDirectory, [recordingBaseName '_component_qc.mat']);
    try
        save(componentQcFile, 'componentQc', '-v7.3');
    catch
        save(componentQcFile, 'componentQc');
    end
end

function [rByChan, varRetByChan] = compute_channelwise_wavelet_qc(pre, post)
    nCh = size(pre, 1);
    rByChan = nan(nCh, 1);
    varRetByChan = nan(nCh, 1);
    for ch = 1:nCh
        rByChan(ch) = compute_global_correlation(pre(ch, :), post(ch, :));
        varRetByChan(ch) = 100 * compute_global_variance(post(ch, :)) / max(compute_global_variance(pre(ch, :)), eps);
    end
end

function txt = concatenate_text_labels(x)
    if isempty(x)
        txt = '';
        return;
    end
    sx = string(x);
    sx = sx(strlength(strtrim(sx)) > 0);
    if isempty(sx)
        txt = '';
    else
        txt = char(strjoin(sx(:)', ', '));
    end
end

function r = estimate_numerical_rank(X)
    X = double(reshape(X, size(X, 1), []));
    if isempty(X)
        r = 0;
        return;
    end
    X = X - mean(X, 2);
    s = svd(X, 'econ');
    if isempty(s) || s(1) == 0
        r = 0;
    else
        r = sum(s > max(size(X)) * eps(s(1)));
    end
end

function v = compute_global_variance(X)
    X = double(X);
    Xc = X - mean(X, 'all');
    v = max(mean(Xc.^2, 'all'), 0);
end

function r = compute_global_correlation(X, Y)
    X = double(X); Y = double(Y);
    Xc = X - mean(X, 'all');
    Yc = Y - mean(Y, 'all');
    vx = sum(Xc.^2, 'all');
    vy = sum(Yc.^2, 'all');
    if vx <= 0 || vy <= 0
        r = NaN;
    else
        r = sum(Xc .* Yc, 'all') / sqrt(vx * vy);
    end
end

function ds = compute_qc_decimation_factor(nSamples, maxSamples)
    if isempty(maxSamples) || maxSamples <= 0 || isinf(maxSamples)
        ds = 1;
    else
        ds = max(1, ceil(nSamples / maxSamples));
    end
end

function seed = derive_recording_seed(randomSeedBase, recordingFileName)
    v = double(char(recordingFileName));
    seed = double(mod(randomSeedBase + sum(v .* (1:numel(v))), 2^31 - 1));
    if seed < 1; seed = randomSeedBase; end
end

function validate_execution_environment(cfg)
    if ~exist(cfg.inputDirectory, 'dir'); error('Input folder does not exist: %s', cfg.inputDirectory); end
    if isfolder(cfg.outputDirectory) && ~isempty(setdiff({dir(cfg.outputDirectory).name}, {'.','..'}))
        error('EEGPreproc:OutputExists', 'Select an empty preprocessing output directory to avoid mixing batches.');
    end
    if ~exist(cfg.channelLocationFile, 'file'); error('Channel location file not found: %s', cfg.channelLocationFile); end

    required = {'pop_loadcnt','readlocs','eeg_checkset','pop_select','pop_eegfiltnew','pop_resample', ...
                'pop_clean_rawdata','wdenoise','sobi_ifc','sobi','pca','eog_fd','fd', ...
                'pop_runica','runica','pop_iclabel','pop_subcomp','pop_interp', ...
                'ref_infinity','pop_saveset'};
    missing = required(~cellfun(@(f) exist(f, 'file') == 2 || exist(f, 'builtin') == 5, required));
    if ~isempty(missing)
        error('Missing required MATLAB/EEGLAB functions: %s', strjoin(missing, ', '));
    end

    pcaPath = char(which('pca'));
    validate_aar_pca_dependency(pcaPath);
end

function validate_aar_pca_dependency(pcaPath)
    if isempty(pcaPath)
        error('pca.m not found on MATLAB path. sobi_ifc requires the AAR custom pca.m.');
    end
    if contains(lower(pcaPath), [filesep 'toolbox' filesep 'stats'])
        error(['sobi_ifc requires the AAR custom pca.m, but MATLAB is resolving pca to: %s. ', ...
               'Move the AAR plugin pca.m earlier on the MATLAB path.'], pcaPath);
    end
    pcaText = fileread(pcaPath);
    pcaTextNoSpace = regexprep(pcaText, '\s+', '');
    sigOK = contains(pcaTextNoSpace, 'function[W,Y]=pca(X,nbc,eigratio)');
    ratioOK = contains(pcaTextNoSpace, 'val(1)/val(nbc)>eigratio');
    covOK = contains(pcaTextNoSpace, 'C=cov(X'')') || contains(pcaTextNoSpace, 'C=cov(X'');');
    if ~(sigOK && ratioOK && covOK)
        error(['Resolved pca.m is not the expected AAR custom PCA required by sobi_ifc. ', ...
               'Current pca resolves to: %s'], pcaPath);
    end
end

function prov = collect_function_provenance()
    fn = {'pop_loadcnt','readlocs','eeg_checkset','pop_select','pop_eegfiltnew','pop_resample', ...
          'pop_clean_rawdata','wdenoise','sobi_ifc','sobi','pca','eog_fd','fd', ...
          'pop_runica','runica','pop_iclabel','pop_subcomp','pop_interp', ...
          'ref_infinity','pop_saveset'};
    prov = struct();
    for k = 1:numel(fn)
        try
            thisPath = which(fn{k});
            if isempty(thisPath)
                prov.(fn{k}) = {};
            else
                prov.(fn{k}) = {thisPath};
            end
        catch
            prov.(fn{k}) = {};
        end
    end
    prov.matlabVersion = version;
    prov.matlabRelease = version('-release');
    prov.created = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
    prov.pcaValidatedAsAAR = true;
end

function verify_worker_function_paths(prov)
    critical = {'pop_loadcnt','eeg_checkset','pop_select','pop_eegfiltnew','pop_resample', ...
                'pop_clean_rawdata','wdenoise','sobi_ifc','sobi','pca','eog_fd','fd', ...
                'pop_runica','runica','pop_iclabel','pop_subcomp', ...
                'pop_interp','ref_infinity','pop_saveset'};
    for k = 1:numel(critical)
        f = critical{k};
        try
            current = which(f);
        catch
            current = '';
        end

        expected = '';
        if isfield(prov, f) && ~isempty(prov.(f))
            if iscell(prov.(f))
                expected = prov.(f){1};
            else
                expected = prov.(f);
            end
        end

        if isempty(current)
            if isempty(expected)
                error('Worker cannot resolve critical function %s. No expected path was stored in master provenance.', f);
            else
                error('Worker cannot resolve critical function %s. Expected: %s', f, char(expected));
            end
        end
        if ~isempty(expected) && ~strcmp(char(current), char(expected))
            error('Worker path mismatch for %s. Expected: %s | Current: %s', f, char(expected), char(current));
        end
    end
    validate_aar_pca_dependency(char(which('pca')));
end

function locs = remove_empty_channel_locations(locs)
    if isempty(locs); return; end
    labels = string({locs.labels});
    keep = strlength(strtrim(labels)) > 0;
    locs = locs(keep);
end

function validate_reference_channel_locations(referenceChannelLocations)
    if numel(referenceChannelLocations) ~= 62
        error('The reference montage must contain 62 scalp channels.');
    end
    labels = normalize_channel_labels({referenceChannelLocations.labels});
    if any(strlength(labels) == 0)
        error('Reference montage contains empty channel labels after normalization.');
    end
    if numel(unique(labels)) ~= numel(labels)
        error('Reference montage contains duplicate channel labels after normalization.');
    end
end

function usePar = configure_parallel_execution(cfg, nRecordings)
    usePar = false;
    if ~cfg.useParallelProcessing || nRecordings < 2; return; end
    if exist('parpool', 'file') ~= 2 || ~license('test', 'Distrib_Computing_Toolbox')
        issue_preprocessing_warning('EEGPreproc:ParallelUnavailable', 'Parallel Computing Toolbox is unavailable. Running serially.');
        return;
    end
    try
        clusterObj = parcluster('local');
        if isempty(cfg.maximumParallelWorkers) || isinf(cfg.maximumParallelWorkers)
            nWorkers = min(nRecordings, clusterObj.NumWorkers);
        else
            nWorkers = min([nRecordings, clusterObj.NumWorkers, cfg.maximumParallelWorkers]);
        end
        nWorkers = max(1, floor(nWorkers));

        pool = gcp('nocreate');
        if isempty(pool)
            parpool(clusterObj, nWorkers);
        elseif pool.NumWorkers ~= nWorkers
            issue_preprocessing_warning('EEGPreproc:ParallelPoolSizeMismatch', ...
                'Using existing pool with %d workers; target was %d.', pool.NumWorkers, nWorkers);
        end
        usePar = true;
    catch ME
        issue_preprocessing_warning('EEGPreproc:ParallelStartupFailed', ...
            'Could not start/use parallel pool. Running serially. Reason: %s', ME.message);
    end
end

function res = initialize_preprocessing_result()
    res = struct('file', '', 'index', NaN, 'status', '', 'reason', '', 'outputFile', '', ...
        'seed', NaN, 'srate', NaN, 'srateAfterResampling', NaN, ...
        'nSamplesOriginal', NaN, 'originalDurationSec', NaN, ...
        'nSamplesAfterSegmentSelection', NaN, 'nSamplesAfterResampling', NaN, ...
        'durationAfterSegmentSelectionSec', NaN, 'durationAfterResamplingSec', NaN, ...
        'nChannelsSelected', NaN, 'auxiliaryChannelsRemoved', '', ...
        'chanlocMatched', false, 'chanlocReordered', false, ...
        'badChannelsRemoved', '', 'badChannelsRemovedStage1', '', ...
        'badChannelsRemovedStage2', '', 'nBadChannelsRemoved', NaN, ...
        'nBadChannelsRemovedStage1', NaN, 'nBadChannelsRemovedStage2', NaN, ...
        'percentGoodChannels', NaN, 'rankAfterICRemoval', NaN, ...
        'rankBeforeInterpolation', NaN, 'rankAfterInterpolation', NaN, ...
        'rankBeforeFinalREST', NaN, 'rankAfterFinalREST', NaN, ...
        'finalRank', NaN, 'finalReference', '', ...
        'analysisSegmentQC', struct(), 'filterQC', struct(), 'resamplingQC', struct(), ...
        'cleanQC', struct(), 'waveletQC', struct(), 'sobiQC', struct(), 'icaQC', struct(), ...
        'montageQC', struct(), 'finalMontageOK', false, 'componentQcFile', '', ...
        'functionProvenance', struct(), 'errorStack', '');
end

function T = summarize_preprocessing_results(results, cfg)
    n = numel(results);
    varDefs = {
        'File','string'; 'Status','string'; 'Reason','string'; 'OutputFile','string';
        'Seed','double'; 'Srate','double'; 'SrateAfterResampling','double'; 'TargetSrate','double';
        'OriginalSamples','double'; 'OriginalDurationSec','double';
        'SegmentStartSec','double'; 'SegmentEndSec','double';
        'SegmentStartSample','double'; 'SegmentEndSample','double';
        'SamplesAfterSegmentSelection','double'; 'SamplesAfterResampling','double';
        'DurationAfterSegmentSelectionSec','double'; 'DurationAfterResamplingSec','double';
        'SelectedChannels','double'; 'AuxiliaryChannelsRemoved','string';
        'BadChannelsRemoved','string'; 'BadChannelsStage1','string'; 'BadChannelsStage2','string';
        'NBadChannelsRemoved','double'; 'NBadChannelsStage1','double'; 'NBadChannelsStage2','double';
        'Clean1TimeAxisPreserved','logical'; 'Clean2TimeAxisPreserved','logical';
        'PercentGoodChannels','double'; 'ChanlocMatched','logical'; 'ChanlocReordered','logical';
        'FilterType','string'; 'FilterImplementation','string';
        'BandpassHz','string'; 'FilterOrderRequested','double'; 'FilterOrderApplied','double'; 'FIRTaps','double'; 'BandpassRAll','double';
        'ResampleApplied','logical'; 'ResampleFunction','string';
        'WaveletFamily','string'; 'WaveletLevel','double'; 'WaveletThresholdRule','string';
        'WaveletVarRetainedPct','double'; 'WaveletRAll','double';
        'SOBI_NComponents','double'; 'SOBI_Selected','string'; 'SOBI_NSelected','double';
        'SOBI_Criterion','string'; 'SOBI_FullWindow','logical'; 'SOBI_EOGReferenceUsed','logical';
        'SOBI_NBCorr','double'; 'SOBI_FDMethod','string';
        'SOBI_FDWindowLengthSamples','double'; 'SOBI_FDWindowShiftSamples','double';
        'SOBI_FDRange','string'; 'SOBI_FDScores','string'; 'SOBI_RankPre','double';
        'SOBI_RankPost','double'; 'SOBI_RankDrop','double'; 'SOBI_RankRemovedSignal','double';
        'SOBI_RemovedSignalVariance','double'; 'SOBI_RemovedVarianceByComponent','string';
        'ICA_RankBefore','double'; 'ICA_NIC','double'; 'ICA_MaxRemove','double';
        'ICA_BrainColumn','double'; 'ICA_MuscleColumn','double'; 'ICA_MuscleThreshold','double';
        'ICA_MuscleCandidates','string'; 'ICA_RemovedICs','string'; 'ICA_NRemoved','double';
        'ICA_RankAfterICRemoval','double'; 'ICA_RankDropICRemoval','double';
        'RankBeforeInterpolation','double'; 'RankAfterInterpolation','double';
        'RankBeforeFinalREST','double'; 'RankAfterFinalREST','double'; 'FinalRank','double';
        'FinalReference','string'; 'ComponentQcFile','string'; 'FinalMontageOK','logical'; 'PCAPath','string'; 'PCAValidated','logical'; 'MATLABRelease','string'};
    varNames = varDefs(:, 1)';
    varTypes = varDefs(:, 2)';
    T = table('Size', [n numel(varNames)], 'VariableTypes', varTypes, 'VariableNames', varNames);

    for v = 1:numel(varNames)
        vn = varNames{v};
        switch varTypes{v}
            case 'double'
                T.(vn)(:) = NaN;
            case 'string'
                T.(vn)(:) = "";
            case 'logical'
                T.(vn)(:) = false;
        end
    end

    for i = 1:n
        r = results(i);
        T.File(i) = string(r.file);
        T.Status(i) = string(r.status);
        T.Reason(i) = string(r.reason);
        T.OutputFile(i) = string(r.outputFile);
        T.Seed(i) = r.seed;
        T.Srate(i) = r.srate;
        T.SrateAfterResampling(i) = r.srateAfterResampling;
        T.TargetSrate(i) = cfg.resamplingRateHz;
        T.OriginalSamples(i) = r.nSamplesOriginal;
        T.OriginalDurationSec(i) = r.originalDurationSec;
        if isfield(r.analysisSegmentQC, 'selectedStartSec')
            T.SegmentStartSec(i) = r.analysisSegmentQC.selectedStartSec;
        end
        if isfield(r.analysisSegmentQC, 'selectedEndSec')
            T.SegmentEndSec(i) = r.analysisSegmentQC.selectedEndSec;
        end
        if isfield(r.analysisSegmentQC, 'startSample')
            T.SegmentStartSample(i) = r.analysisSegmentQC.startSample;
        end
        if isfield(r.analysisSegmentQC, 'endSample')
            T.SegmentEndSample(i) = r.analysisSegmentQC.endSample;
        end
        T.SamplesAfterSegmentSelection(i) = r.nSamplesAfterSegmentSelection;
        T.SamplesAfterResampling(i) = r.nSamplesAfterResampling;
        T.DurationAfterSegmentSelectionSec(i) = r.durationAfterSegmentSelectionSec;
        T.DurationAfterResamplingSec(i) = r.durationAfterResamplingSec;
        T.SelectedChannels(i) = r.nChannelsSelected;
        T.AuxiliaryChannelsRemoved(i) = string(r.auxiliaryChannelsRemoved);
        T.BadChannelsRemoved(i) = string(r.badChannelsRemoved);
        T.BadChannelsStage1(i) = string(r.badChannelsRemovedStage1);
        T.BadChannelsStage2(i) = string(r.badChannelsRemovedStage2);
        T.NBadChannelsRemoved(i) = r.nBadChannelsRemoved;
        T.NBadChannelsStage1(i) = r.nBadChannelsRemovedStage1;
        T.NBadChannelsStage2(i) = r.nBadChannelsRemovedStage2;
        if isfield(r.cleanQC, 'stage1'); T.Clean1TimeAxisPreserved(i) = r.cleanQC.stage1.timeAxisPreserved; end
        if isfield(r.cleanQC, 'stage2'); T.Clean2TimeAxisPreserved(i) = r.cleanQC.stage2.timeAxisPreserved; end
        T.PercentGoodChannels(i) = r.percentGoodChannels;
        T.ChanlocMatched(i) = r.chanlocMatched;
        T.ChanlocReordered(i) = r.chanlocReordered;
        T.ComponentQcFile(i) = string(r.componentQcFile);
        T.FinalMontageOK(i) = r.finalMontageOK;
        if isfield(r, 'rankBeforeInterpolation'); T.RankBeforeInterpolation(i) = r.rankBeforeInterpolation; end
        if isfield(r, 'rankAfterInterpolation'); T.RankAfterInterpolation(i) = r.rankAfterInterpolation; end
        if isfield(r, 'rankBeforeFinalREST'); T.RankBeforeFinalREST(i) = r.rankBeforeFinalREST; end
        if isfield(r, 'rankAfterFinalREST'); T.RankAfterFinalREST(i) = r.rankAfterFinalREST; end
        if isfield(r, 'finalRank'); T.FinalRank(i) = r.finalRank; end
        if isfield(r, 'finalReference'); T.FinalReference(i) = string(r.finalReference); end
        if isfield(r.functionProvenance, 'pca') && ~isempty(r.functionProvenance.pca)
            if iscell(r.functionProvenance.pca)
                T.PCAPath(i) = string(r.functionProvenance.pca{1});
            else
                T.PCAPath(i) = string(r.functionProvenance.pca);
            end
        end
        if isfield(r.functionProvenance, 'pcaValidatedAsAAR')
            T.PCAValidated(i) = logical(r.functionProvenance.pcaValidatedAsAAR);
        end
        if isfield(r.functionProvenance, 'matlabRelease')
            T.MATLABRelease(i) = string(r.functionProvenance.matlabRelease);
        end

        if isfield(r.filterQC, 'filterType')
            T.FilterType(i) = string(r.filterQC.filterType);
        end
        if isfield(r.filterQC, 'implementation')
            T.FilterImplementation(i) = string(r.filterQC.implementation);
        end
        if isfield(r.filterQC, 'bandpass')
            T.BandpassHz(i) = string(mat2str(r.filterQC.bandpass));
        end
        T.FilterOrderRequested(i) = extract_numeric_field(r.filterQC, 'filterOrderRequested');
        T.FilterOrderApplied(i) = extract_numeric_field(r.filterQC, 'filterOrderApplied');
        T.FIRTaps(i) = extract_numeric_field(r.filterQC, 'nTaps');
        T.BandpassRAll(i) = extract_numeric_field(r.filterQC, 'bandpassRAll');
        if isfield(r.resamplingQC, 'applied'); T.ResampleApplied(i) = logical(r.resamplingQC.applied); end
        if isfield(r.resamplingQC, 'implementation'); T.ResampleFunction(i) = string(r.resamplingQC.implementation); end

        if isfield(r.waveletQC, 'varRetainedPct')
            T.WaveletFamily(i) = string(r.waveletQC.family);
            T.WaveletLevel(i) = r.waveletQC.level;
            T.WaveletThresholdRule(i) = string(r.waveletQC.thresholdRule);
            T.WaveletVarRetainedPct(i) = r.waveletQC.varRetainedPct;
            T.WaveletRAll(i) = r.waveletQC.rAll;
        end
        if isfield(r.sobiQC, 'nSobiComponents')
            T.SOBI_NComponents(i) = r.sobiQC.nSobiComponents;
            T.SOBI_Selected(i) = convert_numeric_array_to_string(r.sobiQC.selectedComponents);
            T.SOBI_NSelected(i) = r.sobiQC.nSelected;
            if isfield(r.sobiQC, 'criterion'); T.SOBI_Criterion(i) = string(r.sobiQC.criterion); end
            if isfield(r.sobiQC, 'fullWindow'); T.SOBI_FullWindow(i) = logical(r.sobiQC.fullWindow); end
            if isfield(r.sobiQC, 'eogReferenceUsed'); T.SOBI_EOGReferenceUsed(i) = logical(r.sobiQC.eogReferenceUsed); end
            if isfield(r.sobiQC, 'sobiNbcorr'); T.SOBI_NBCorr(i) = r.sobiQC.sobiNbcorr; end
            if isfield(r.sobiQC, 'fdMethod'); T.SOBI_FDMethod(i) = string(r.sobiQC.fdMethod); end
            if isfield(r.sobiQC, 'fdWindowLengthSamples'); T.SOBI_FDWindowLengthSamples(i) = r.sobiQC.fdWindowLengthSamples; end
            if isfield(r.sobiQC, 'fdWindowShiftSamples'); T.SOBI_FDWindowShiftSamples(i) = r.sobiQC.fdWindowShiftSamples; end
            T.SOBI_FDRange(i) = convert_numeric_array_to_string(r.sobiQC.eogFdRange);
            T.SOBI_FDScores(i) = convert_numeric_array_to_string(r.sobiQC.fdScores);
            T.SOBI_RankPre(i) = r.sobiQC.rankPre;
            T.SOBI_RankPost(i) = r.sobiQC.rankPost;
            T.SOBI_RankDrop(i) = r.sobiQC.rankDrop;
            T.SOBI_RankRemovedSignal(i) = r.sobiQC.rankRemovedSignal;
            T.SOBI_RemovedSignalVariance(i) = r.sobiQC.removedSignalVariance;
            T.SOBI_RemovedVarianceByComponent(i) = convert_numeric_array_to_string(r.sobiQC.removedVarianceByComponent);
        end
        if isfield(r.icaQC, 'nIC')
            T.ICA_RankBefore(i) = r.icaQC.rankBeforeICA;
            T.ICA_NIC(i) = r.icaQC.nIC;
            T.ICA_MaxRemove(i) = r.icaQC.maxRemove;
            if isfield(r.icaQC, 'iclabelBrainColumn'); T.ICA_BrainColumn(i) = r.icaQC.iclabelBrainColumn; end
            if isfield(r.icaQC, 'iclabelMuscleColumn'); T.ICA_MuscleColumn(i) = r.icaQC.iclabelMuscleColumn; end
            if isfield(r.icaQC, 'muscleThreshold'); T.ICA_MuscleThreshold(i) = r.icaQC.muscleThreshold; end
            T.ICA_MuscleCandidates(i) = convert_numeric_array_to_string(r.icaQC.muscleCandidates);
            T.ICA_RemovedICs(i) = convert_numeric_array_to_string(r.icaQC.removedICs);
            T.ICA_NRemoved(i) = r.icaQC.nRemovedICs;
            if isfield(r.icaQC, 'rankAfterICRemoval'); T.ICA_RankAfterICRemoval(i) = r.icaQC.rankAfterICRemoval; end
            if isfield(r.icaQC, 'rankDropICRemoval'); T.ICA_RankDropICRemoval(i) = r.icaQC.rankDropICRemoval; end
        end
    end
end

function val = extract_numeric_field(s, fieldName)
    val = NaN;
    if isfield(s, fieldName) && ~isempty(s.(fieldName)) && isnumeric(s.(fieldName))
        val = s.(fieldName);
    end
end

function s = convert_numeric_array_to_string(x)
    if isempty(x)
        s = "";
    else
        s = string(mat2str(x));
    end
end

function prov = create_summary_metadata(T, matFile, xlsxFile, csvFile)
    prov = struct();
    prov.created = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
    prov.tableRows = height(T);
    prov.tableVariables = width(T);
    prov.variableNames = T.Properties.VariableNames;
    prov.outputFiles = struct('mat', matFile, 'xlsx', xlsxFile, 'csv', csvFile);
    prov.matlabVersion = version;
    prov.matlabRelease = version('-release');
    prov.matExists = false;
    prov.xlsxExists = false;
    prov.csvExists = false;
    prov.note = ['The MAT file stores the same summaryTable written to XLSX and CSV, ' ...
                 'plus nested per-subject results and cfg/provenance.'];
end

function write_summary_csv(T, csvFile)
    try
        writetable(T, csvFile);
    catch ME
        error('EEGPreproc:SummaryCsvWriteFailed', ...
            'Could not write QC summary as .csv: %s', ME.message);
    end
    if exist(csvFile, 'file') ~= 2
        error('EEGPreproc:SummaryCsvMissing', ...
            'QC summary .csv file was not created: %s', csvFile);
    end
end

function write_summary_xlsx(T, xlsxFile)
    try
        writetable(T, xlsxFile, 'FileType', 'spreadsheet', 'Sheet', 'QC_Summary');
    catch ME1
        try
            writetable(T, xlsxFile, 'Sheet', 'QC_Summary');
        catch ME2
            try
                writetable(T, xlsxFile);
            catch ME3
                error('EEGPreproc:SummaryXlsxWriteFailed', ...
                    ['Could not write QC summary as .xlsx: %s\n' ...
                     'Fallback with Sheet failed: %s\n' ...
                     'Fallback without spreadsheet options failed: %s'], ...
                    ME1.message, ME2.message, ME3.message);
            end
        end
    end

    if exist(xlsxFile, 'file') ~= 2
        error('EEGPreproc:SummaryXlsxMissing', ...
            'QC summary .xlsx file was not created: %s', xlsxFile);
    end
end

function write_processing_error_log(results, logFile)
    fid = fopen(logFile, 'w');
    if fid == -1; issue_preprocessing_warning('EEGPreproc:ErrorLogWriteFailed', 'Could not write error log: %s.', logFile); return; end
    fprintf(fid, 'Error Log\n\n');
    for i = 1:numel(results)
        if strcmp(results(i).status, 'error')
            fprintf(fid, '------------------------------\n');
            fprintf(fid, 'File: %s\nMessage: %s\nStack:\n%s\n', ...
                    results(i).file, results(i).reason, results(i).errorStack);
        end
    end
    fclose(fid);
end

function write_interpolation_records(results, outDir)
    n = numel(results);
    rejectedParticipants = cell(n, 4);
    interpolateChan = cell(n, 2);
    for i = 1:n
        if strcmp(results(i).status, 'rejected') || strcmp(results(i).status, 'error')
            rejectedParticipants{i, 1} = results(i).file;
            rejectedParticipants{i, 2} = num2str(results(i).nBadChannelsRemoved);
            rejectedParticipants{i, 3} = results(i).reason;
            if strcmp(results(i).status, 'error')
                rejectedParticipants{i, 4} = 'Error during processing';
            end
        end
        if strcmp(results(i).status, 'processed') && strlength(string(results(i).badChannelsRemoved)) > 0
            interpolateChan{i, 1} = results(i).file;
            interpolateChan{i, 2} = results(i).badChannelsRemoved;
        end
    end
    save(fullfile(outDir, 'interpolation_info.mat'), 'rejectedParticipants', 'interpolateChan');
end

function s = format_exception_stack(st)
    lines = strings(numel(st), 1);
    for i = 1:numel(st)
        lines(i) = sprintf('%s | %s | line %d', st(i).file, st(i).name, st(i).line);
    end
    s = strjoin(lines, newline);
end

function issue_preprocessing_warning(id, fmt, varargin)
    if nargin < 2
        fmt = '';
    end
    msg = sprintf(char(fmt), varargin{:});
    warning(char(id), '%s', msg);
end

function xlsxFile = compute_microstate_unbiased_pli2(inputDir)
% compute_microstate_unbiased_pli2.m
% Deterministic microstate-dependent functional connectivity pipeline computing
% zero-truncated finite-sample-unbiased squared Phase Lag Index (Vinck et al., 2011)
% across narrow-band resting-state EEG and five-class MICROSTATELAB backfit labels.
% Dependencies: MATLAB R2024b, EEGLAB (pop_loadset, pop_eegfiltnew).

cfg = struct();

if nargin < 1, inputDir = fullfile('data', 'microstate_backfit_sets'); end
cfg.inputDir = char(inputDir);

cfg.ms_num = 5;

cfg.expectedSRate = 128;
cfg.enforceSRate = true;
cfg.srateTolerance = 1e-6;

cfg.referenceWindowSecForQC = 2;

cfg.primaryMetric = 'unbiased_pli2_nonneg';

cfg.saveAuxiliaryMetricsInMAT = true;

cfg.writeAuxiliaryMetricSheets = false;
cfg.auxiliaryMetrics = {'raw_pooled_pli', 'unbiased_pli2_raw', 'sqrt_unbiased_pli2'};

cfg.pairBlockSize = 512;

cfg.minTotalLabelSecForQC = 10;
cfg.minCyclesAtBandLowForQC = 40;

cfg.useParallel = false;

cfg.allowExtraChannels = false;

cfg.manifestFilename = 'subject_manifest.csv';

cfg.EEG_bands = struct( ...
    'EEG_TH', [4, 8], ...
    'EEG_AT', [8, 12], ...
    'EEG_BT', [12, 30]);

cfg.outputPrefix = 'pli2';

if exist('pop_loadset', 'file') == 0 || exist('pop_eegfiltnew', 'file') == 0
    error(['EEGLAB functions pop_loadset/pop_eegfiltnew were not found. ', ...
           'Initialize EEGLAB and firfilt on the MATLAB path.']);
end

if ~isfolder(cfg.inputDir)
    error('cfg.inputDir does not exist: %s', cfg.inputDir);
end

FileData_all = dir(fullfile(cfg.inputDir, '*.set'));
if isempty(FileData_all)
    error('No .set files found in: %s', cfg.inputDir);
end
[~, sortIdx] = sort({FileData_all.name});
FileData_all = FileData_all(sortIdx);
fileNames = string({FileData_all.name})';
nFile = numel(fileNames);

cfg.band_names = fieldnames(cfg.EEG_bands);
cfg.nBand = numel(cfg.band_names);
cfg.timestamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss_SSS'));
cfg.outputDir = fullfile('data', 'pli', cfg.timestamp);
subjectIDs = local_get_subject_ids(fileNames, cfg);
if isfolder(cfg.outputDir), error('The connectivity output directory already exists.'); end
mkdir(cfg.outputDir);

fprintf('\n=== Microstate-segmented pooled unbiased PLI^2 pipeline started: %s ===\n', cfg.timestamp);
fprintf('Input folder: %s\n', cfg.inputDir);
fprintf('Number of .set files: %d\n', nFile);
fprintf('Primary metric: %s\n', cfg.primaryMetric);
fprintf('No windowing is used for the primary estimator. Reference window for QC only: %.3g s\n', cfg.referenceWindowSecForQC);

EEG_first = pop_loadset('filename', char(fileNames(1)), 'filepath', cfg.inputDir);
local_assert_continuous_set(EEG_first, fileNames(1));

if cfg.enforceSRate && abs(double(EEG_first.srate) - cfg.expectedSRate) > cfg.srateTolerance
    error('Template file sampling rate is %.12g Hz, expected %.12g Hz.', double(EEG_first.srate), cfg.expectedSRate);
end

templateLabels = string({EEG_first.chanlocs.labels});
templateLabels = templateLabels(:);
if any(strlength(templateLabels) == 0)
    error('The first file contains empty channel labels; cannot define a reliable template.');
end
if numel(unique(templateLabels)) ~= numel(templateLabels)
    error('The first file contains duplicated channel labels; cannot define a reliable template.');
end
nChan = numel(templateLabels);
clear EEG_first;
if nChan ~= 62 || any(cellfun(@isempty, regexp(cellstr(templateLabels), '^[A-Za-z][A-Za-z0-9_]*$', 'once'))) || ...
        numel(unique(upper(templateLabels))) ~= nChan
    error('Expected 62 distinct channel labels without punctuation or spaces.');
end
fprintf('Template channels: %d\n', nChan);
fprintf('Bands: %s\n', char(strjoin(string(cfg.band_names), ', ')));

doParallel = false;
if cfg.useParallel
    if exist('parpool', 'file') ~= 0 && license('test', 'Distrib_Computing_Toolbox')
        doParallel = true;
        if isempty(gcp('nocreate'))
            parpool;
        end
    else
        warning('Parallel Computing Toolbox is unavailable. Running sequentially.');
    end
end

connResults     = cell(nFile, 1);
metricResults   = cell(nFile, 1);
qcMetricTables  = cell(nFile, 1);
channelQCTables = cell(nFile, 1);
metaStructs     = cell(nFile, 1);

if doParallel
    parfor iSubj = 1:nFile
        [connResults{iSubj}, metricResults{iSubj}, qcMetricTables{iSubj}, ...
            channelQCTables{iSubj}, metaStructs{iSubj}] = local_process_subject( ...
            fileNames(iSubj), subjectIDs(iSubj), cfg, templateLabels);
    end
else
    for iSubj = 1:nFile
        [connResults{iSubj}, metricResults{iSubj}, qcMetricTables{iSubj}, ...
            channelQCTables{iSubj}, metaStructs{iSubj}] = local_process_subject( ...
            fileNames(iSubj), subjectIDs(iSubj), cfg, templateLabels);
    end
end

qcMetricAll = vertcat(qcMetricTables{:});
qcChannelAll = vertcat(channelQCTables{:});

fprintf('\nAll subjects processed successfully.\n');

triuMask = triu(true(nChan), 1);
nPairs = nnz(triuMask);
pairNames = local_make_pair_names(templateLabels);

xlsxFile = fullfile(cfg.outputDir, sprintf('%s_%s.xlsx', cfg.outputPrefix, cfg.timestamp));
matFile  = fullfile(cfg.outputDir, sprintf('%s_fullResults_%s.mat', cfg.outputPrefix, cfg.timestamp));

for iBand = 1:cfg.nBand
    bandName = cfg.band_names{iBand};
    shortBandName = erase(string(bandName), 'EEG_');

    for msClass = 1:cfg.ms_num
        sheetName = sprintf('%s_MS%d', char(shortBandName), msClass);
        valuesMatrix = nan(nFile, nPairs);

        for iSubj = 1:nFile
            if isfield(connResults{iSubj}, bandName) && numel(connResults{iSubj}.(bandName)) >= msClass
                connMatrix = connResults{iSubj}.(bandName){msClass};
                if ~isempty(connMatrix) && all(size(connMatrix) == [nChan, nChan])
                    valuesMatrix(iSubj, :) = connMatrix(triuMask).';
                end
            end
        end

        headerRow = [{'ID'}, cellstr(pairNames(:).')];
        sheetData = [headerRow; [cellstr(subjectIDs), num2cell(valuesMatrix)]];
        writecell(sheetData, xlsxFile, 'Sheet', sheetName);
        fprintf('Primary connectivity sheet written: %s\n', sheetName);
    end
end

if cfg.writeAuxiliaryMetricSheets
    for iMetric = 1:numel(cfg.auxiliaryMetrics)
        metricName = cfg.auxiliaryMetrics{iMetric};
        for iBand = 1:cfg.nBand
            bandName = cfg.band_names{iBand};
            shortBandName = erase(string(bandName), 'EEG_');
            for msClass = 1:cfg.ms_num
                sheetName = sprintf('%s_%s_MS%d', local_short_metric_name(metricName), char(shortBandName), msClass);
                if strlength(string(sheetName)) > 31
                    sheetName = char(extractBefore(string(sheetName), 32));
                end
                valuesMatrix = nan(nFile, nPairs);
                for iSubj = 1:nFile
                    if isfield(metricResults{iSubj}, bandName) && numel(metricResults{iSubj}.(bandName)) >= msClass
                        M = metricResults{iSubj}.(bandName){msClass}.(metricName);
                        if ~isempty(M) && all(size(M) == [nChan, nChan])
                            valuesMatrix(iSubj, :) = M(triuMask).';
                        end
                    end
                end
                headerRow = [{'ID'}, cellstr(pairNames(:).')];
                sheetData = [headerRow; [cellstr(subjectIDs), num2cell(valuesMatrix)]];
                writecell(sheetData, xlsxFile, 'Sheet', sheetName);
                fprintf('Auxiliary connectivity sheet written: %s\n', sheetName);
            end
        end
    end
end

temporalTables = cellfun(@(m) m.Temporal, metaStructs, 'UniformOutput', false);
temporal = vertcat(temporalTables{:});
temporal = addvars(temporal, subjectIDs, 'Before', 1, 'NewVariableNames', 'ID');
writetable(temporal, xlsxFile, 'Sheet', 'Temporal');
writetable(qcMetricAll,  xlsxFile, 'Sheet', 'QC_PooledSamples');
writetable(qcChannelAll, xlsxFile, 'Sheet', 'QC_ChannelLayout');

channelTable = table((1:nChan)', templateLabels, 'VariableNames', {'ChannelIndex', 'Label'});
writetable(channelTable, xlsxFile, 'Sheet', 'ChannelLabels');

runInfo = local_make_runinfo_table(cfg, nFile, nChan, doParallel, matFile, xlsxFile);
writetable(runInfo, xlsxFile, 'Sheet', 'RunInfo');

if ~cfg.saveAuxiliaryMetricsInMAT
    metricResults = [];
end
save(matFile, 'cfg', 'fileNames', 'subjectIDs', 'templateLabels', 'pairNames', ...
    'triuMask', 'connResults', 'metricResults', 'qcMetricAll', 'qcChannelAll', ...
    'metaStructs', '-v7.3');

fprintf('\nExcel export complete: %s\n', xlsxFile);
fprintf('MAT export complete:   %s\n', matFile);
fprintf('=== Pipeline complete ===\n');
end

function [connStruct, metricStruct, qcMetric, qcChannel, meta] = local_process_subject(fileName, subjectID, cfg, templateLabels)
    EEG = pop_loadset('filename', char(fileName), 'filepath', cfg.inputDir);
    local_assert_continuous_set(EEG, fileName);

    srate = double(EEG.srate);
    if cfg.enforceSRate && abs(srate - cfg.expectedSRate) > cfg.srateTolerance
        error('Subject %s has sampling rate %.12g Hz, expected %.12g Hz.', char(fileName), srate, cfg.expectedSRate);
    end

    [EEG, qcChannel] = local_validate_and_reorder_channels(EEG, templateLabels, cfg, fileName, subjectID);

    labels = local_get_microstate_labels(EEG, cfg.ms_num, fileName);
    temporal = microstate_temporal_features(labels, srate);
    nTime = size(EEG.data, 2);
    nChanLocal = numel(templateLabels);
    referenceWindowSamples = round(srate * cfg.referenceWindowSecForQC);
    upperMaskLocal = triu(true(nChanLocal), 1);

    nUnlabeled = nnz(labels == 0);
    nInvalidLabels = nnz(labels < 0 | labels > cfg.ms_num | labels ~= fix(labels));

    connStruct = struct();
    metricStruct = struct();

    nRows = cfg.nBand * cfg.ms_num;
    SubjectID             = strings(nRows, 1);
    FileName              = strings(nRows, 1);
    Band                  = strings(nRows, 1);
    BandLowHz             = nan(nRows, 1);
    BandHighHz            = nan(nRows, 1);
    MicrostateClass       = nan(nRows, 1);
    TotalLabelSamples     = nan(nRows, 1);
    TotalLabelSec         = nan(nRows, 1);
    PooledUsedSamples     = nan(nRows, 1);
    DiscardedSamples      = nan(nRows, 1);
    Equivalent2sNEpochs   = nan(nRows, 1);
    ReferenceWindowSamples = nan(nRows, 1);
    UnusedTailSamplesIfWindowed = nan(nRows, 1);
    CoveragePercent       = nan(nRows, 1);
    MinCyclesAtBandLow    = nan(nRows, 1);
    BelowMinSecQC         = false(nRows, 1);
    BelowMinCyclesQC      = false(nRows, 1);
    InsufficientForEstimator = false(nRows, 1);
    UnlabeledSamples      = nan(nRows, 1);
    InvalidLabelSamples   = nan(nRows, 1);
    SRate                 = nan(nRows, 1);
    Estimator             = strings(nRows, 1);
    PrimaryMetric         = strings(nRows, 1);
    NegativePLI2EdgesBeforeTruncation = nan(nRows, 1);
    ProportionNegativePLI2EdgesBeforeTruncation = nan(nRows, 1);
    MeanRawPooledPLI      = nan(nRows, 1);
    MeanUnbiasedPLI2Raw   = nan(nRows, 1);
    MeanUnbiasedPLI2Nonnegative = nan(nRows, 1);
    MeanSqrtUnbiasedPLI2  = nan(nRows, 1);
    MeanPrimaryMetric     = nan(nRows, 1);
    SamplingMethod        = strings(nRows, 1);

    row = 0;

    for iBand = 1:cfg.nBand
        bandName = cfg.band_names{iBand};
        bandRange = cfg.EEG_bands.(bandName);

        EEG_filtered = pop_eegfiltnew(EEG, 'locutoff', bandRange(1), 'hicutoff', bandRange(2));
        data = double(EEG_filtered.data);

        if any(~isfinite(data(:)))
            error('Non-finite values detected after filtering in %s, band %s.', char(fileName), bandName);
        end
        if size(data, 1) ~= nChanLocal || size(data,2) ~= nTime
            error('EEG dimensions changed unexpectedly after filtering in %s, band %s.', char(fileName), bandName);
        end

        analyticData = complex(zeros(size(data), 'double'));
        for ch = 1:nChanLocal
            signal = data(ch, :);
            analyticData(ch, :) = signal + 1i * local_padded_hilbert(signal);
        end

        Ph = angle(analyticData).';

        connStruct.(bandName) = cell(cfg.ms_num, 1);
        metricStruct.(bandName) = cell(cfg.ms_num, 1);

        for msClass = 1:cfg.ms_num
            row = row + 1;

            phaseMS = Ph(labels == msClass, :);
            totalLabelSamples = size(phaseMS, 1);

            [primaryMat, metrics, estimatorStats] = pooled_unbiased_pli2( ...
                phaseMS, cfg.primaryMetric, cfg.pairBlockSize);

            connStruct.(bandName){msClass} = primaryMat;
            metricStruct.(bandName){msClass} = metrics;

            equivNEpoch = floor(totalLabelSamples / referenceWindowSamples);
            equivUsed = equivNEpoch * referenceWindowSamples;
            equivTail = totalLabelSamples - equivUsed;
            totalSec = totalLabelSamples / srate;
            minCycles = totalSec * bandRange(1);

            SubjectID(row)             = subjectID;
            FileName(row)              = fileName;
            Band(row)                  = string(bandName);
            BandLowHz(row)             = bandRange(1);
            BandHighHz(row)            = bandRange(2);
            MicrostateClass(row)       = msClass;
            TotalLabelSamples(row)     = totalLabelSamples;
            TotalLabelSec(row)         = totalSec;
            PooledUsedSamples(row)     = totalLabelSamples;
            DiscardedSamples(row)      = 0;
            Equivalent2sNEpochs(row)   = equivNEpoch;
            ReferenceWindowSamples(row) = referenceWindowSamples;
            UnusedTailSamplesIfWindowed(row) = equivTail;
            CoveragePercent(row)       = 100 * totalLabelSamples / nTime;
            MinCyclesAtBandLow(row)    = minCycles;
            BelowMinSecQC(row)         = totalSec < cfg.minTotalLabelSecForQC;
            BelowMinCyclesQC(row)      = minCycles < cfg.minCyclesAtBandLowForQC;
            InsufficientForEstimator(row) = totalLabelSamples < 2;
            UnlabeledSamples(row)      = nUnlabeled;
            InvalidLabelSamples(row)   = nInvalidLabels;
            SRate(row)                 = srate;
            Estimator(row)             = 'pooled_unbiased_PLI2';
            PrimaryMetric(row)         = string(cfg.primaryMetric);
            NegativePLI2EdgesBeforeTruncation(row) = estimatorStats.NegativePLI2EdgesBeforeTruncation;
            ProportionNegativePLI2EdgesBeforeTruncation(row) = estimatorStats.ProportionNegativePLI2EdgesBeforeTruncation;
            MeanRawPooledPLI(row)      = mean(metrics.raw_pooled_pli(upperMaskLocal), 'omitnan');
            MeanUnbiasedPLI2Raw(row)   = mean(metrics.unbiased_pli2_raw(upperMaskLocal), 'omitnan');
            MeanUnbiasedPLI2Nonnegative(row) = mean(metrics.unbiased_pli2_nonneg(upperMaskLocal), 'omitnan');
            MeanSqrtUnbiasedPLI2(row)  = mean(metrics.sqrt_unbiased_pli2(upperMaskLocal), 'omitnan');
            MeanPrimaryMetric(row)     = mean(primaryMat(upperMaskLocal), 'omitnan');
            SamplingMethod(row)        = 'pooled_all_state_labelled_samples_no_windowing';
        end
    end

    qcMetric = table(SubjectID, FileName, Band, BandLowHz, BandHighHz, MicrostateClass, ...
        TotalLabelSamples, TotalLabelSec, PooledUsedSamples, DiscardedSamples, ...
        Equivalent2sNEpochs, ReferenceWindowSamples, UnusedTailSamplesIfWindowed, ...
        CoveragePercent, MinCyclesAtBandLow, BelowMinSecQC, BelowMinCyclesQC, ...
        InsufficientForEstimator, UnlabeledSamples, InvalidLabelSamples, SRate, ...
        Estimator, PrimaryMetric, NegativePLI2EdgesBeforeTruncation, ...
        ProportionNegativePLI2EdgesBeforeTruncation, MeanRawPooledPLI, ...
        MeanUnbiasedPLI2Raw, MeanUnbiasedPLI2Nonnegative, MeanSqrtUnbiasedPLI2, ...
        MeanPrimaryMetric, SamplingMethod);

    meta = struct();
    meta.SubjectID = subjectID;
    meta.FileName = fileName;
    meta.SRate = srate;
    meta.NTime = nTime;
    meta.NChannels = nChanLocal;
    meta.Estimator = 'pooled_unbiased_PLI2';
    meta.PrimaryMetric = cfg.primaryMetric;
    meta.ReferenceWindowSamplesForQC = referenceWindowSamples;
    meta.ReferenceWindowSecForQC = cfg.referenceWindowSecForQC;

    meta.Temporal = temporal;
end

function labels = local_get_microstate_labels(EEG, msNum, fileName)
    if ~isfield(EEG, 'msinfo') || ~isfield(EEG.msinfo, 'MSStats')
        error('Missing EEG.msinfo.MSStats in %s.', char(fileName));
    end
    if numel(EEG.msinfo.MSStats) < msNum
        error('EEG.msinfo.MSStats(%d) does not exist in %s.', msNum, char(fileName));
    end
    if ~isfield(EEG.msinfo.MSStats(msNum), 'MSClass') || isempty(EEG.msinfo.MSStats(msNum).MSClass)
        error('Missing EEG.msinfo.MSStats(%d).MSClass in %s.', msNum, char(fileName));
    end

    rawLabels = EEG.msinfo.MSStats(msNum).MSClass;
    validateattributes(rawLabels, {'numeric'}, {'real','vector','finite','integer','>=',0,'<=',msNum});
    labels = double(rawLabels(:));
    nTime = size(EEG.data, 2);

    if numel(labels) ~= nTime
        error(['MSClass length mismatch in %s: length(labels)=%d, data time points=%d. ', ...
               'This script expects continuous data with one microstate label per sample.'], ...
               char(fileName), numel(labels), nTime);
    end
    if any(~isfinite(labels))
        error('Non-finite microstate labels found in %s.', char(fileName));
    end
end

function [EEG, qcChannel] = local_validate_and_reorder_channels(EEG, templateLabels, cfg, fileName, subjectID)
    thisLabels = string({EEG.chanlocs.labels});
    thisLabels = thisLabels(:);

    if any(strlength(thisLabels) == 0)
        error('Empty channel label found in %s.', char(fileName));
    end
    if numel(unique(thisLabels)) ~= numel(thisLabels)
        error('Duplicated channel labels found in %s.', char(fileName));
    end

    missingLabels = setdiff(templateLabels, thisLabels, 'stable');
    extraLabels = setdiff(thisLabels, templateLabels, 'stable');

    if ~isempty(missingLabels)
        error('Subject %s is missing template channels: %s', char(fileName), char(strjoin(missingLabels, ', ')));
    end
    if ~isempty(extraLabels) && ~cfg.allowExtraChannels
        error(['Subject %s contains extra channels not present in the template: %s. ', ...
               'Set cfg.allowExtraChannels=true only if dropping extra channels is intended.'], ...
               char(fileName), char(strjoin(extraLabels, ', ')));
    end

    [tf, loc] = ismember(templateLabels, thisLabels);
    if ~all(tf)
        error('Internal channel matching failure in %s.', char(fileName));
    end

    reordered = ~isequal(thisLabels, templateLabels) || numel(thisLabels) ~= numel(templateLabels);
    if reordered
        EEG.data = EEG.data(loc, :, :);
        EEG.chanlocs = EEG.chanlocs(loc);
        EEG.nbchan = numel(templateLabels);
    end

    SubjectID = subjectID;
    FileName = fileName;
    OriginalNChannels = numel(thisLabels);
    TemplateNChannels = numel(templateLabels);
    ReorderedOrDropped = reordered;
    MissingTemplateLabels = strjoin(missingLabels, ',');
    ExtraLabels = strjoin(extraLabels, ',');

    qcChannel = table(SubjectID, FileName, OriginalNChannels, TemplateNChannels, ...
        ReorderedOrDropped, MissingTemplateLabels, ExtraLabels);
end

function local_assert_continuous_set(EEG, fileName)
    if ~isfield(EEG, 'data') || isempty(EEG.data)
        error('EEG.data is empty in %s.', char(fileName));
    end
    if ~ismatrix(EEG.data) || EEG.trials ~= 1
        error(['%s appears to be epoched or non-2D. This pipeline expects continuous ', ...
               'channel x time EEGLAB data with EEG.trials == 1.'], char(fileName));
    end
    if ~isnumeric(EEG.data) || ~isreal(EEG.data) || any(~isfinite(EEG.data(:))) || ...
            size(EEG.data, 1) ~= numel(EEG.chanlocs) || size(EEG.data, 1) ~= EEG.nbchan || ...
            EEG.pnts ~= round(90 * EEG.srate)
        error('Each input must contain 90 seconds of finite, continuous EEG with complete channel metadata.');
    end
    if size(EEG.data, 2) ~= EEG.pnts
        error('EEG.pnts does not match data time dimension in %s.', char(fileName));
    end
    if ~isfield(EEG, 'srate') || isempty(EEG.srate) || ~isfinite(double(EEG.srate)) || EEG.srate <= 0
        error('Invalid EEG.srate in %s.', char(fileName));
    end
end

function subjectIDs = local_get_subject_ids(fileNames, cfg)
    manifestPath = fullfile(cfg.inputDir, cfg.manifestFilename);
    if ~isfile(manifestPath)
        error('Microstate:Manifest', 'Provide a private subject_manifest.csv with FileName and ID columns.');
    end
    T = readtable(manifestPath, 'TextType', 'string', 'VariableNamingRule', 'preserve');
    if ~all(ismember({'FileName','ID'}, T.Properties.VariableNames)) || height(T) ~= numel(fileNames)
        error('Microstate:Manifest', 'Require one FileName and ID row per input .set file.');
    end
    [found, order] = ismember(fileNames, string(T.FileName));
    if ~all(found) || numel(unique(order)) ~= numel(fileNames)
        error('Microstate:Manifest', 'Manifest filenames must match all input .set files exactly once.');
    end
    subjectIDs = strtrim(string(T.ID(order)));
    if any(ismissing(subjectIDs)) || numel(unique(lower(subjectIDs))) ~= numel(fileNames) || ...
            any(cellfun(@isempty, regexp(cellstr(subjectIDs), '^[A-Za-z][A-Za-z0-9_-]*$', 'once')))
        error('Microstate:Manifest', 'Require distinct study pseudonyms beginning with a letter.');
    end
end

function pairNames = local_make_pair_names(chanLabels)
    nChan = numel(chanLabels);
    nPairs = nChan * (nChan - 1) / 2;
    pairNames = strings(1, nPairs);
    idx = 1;

    for jChan = 2:nChan
        for iChan = 1:(jChan - 1)
            pairNames(idx) = chanLabels(iChan) + "-" + chanLabels(jChan);
            idx = idx + 1;
        end
    end
end

function shortName = local_short_metric_name(metricName)
    switch metricName
        case 'raw_pooled_pli'
            shortName = 'rawPLI';
        case 'unbiased_pli2_raw'
            shortName = 'uPLI2raw';
        case 'unbiased_pli2_nonneg'
            shortName = 'uPLI2pos';
        case 'sqrt_unbiased_pli2'
            shortName = 'sqrtuPLI2';
        otherwise
            shortName = regexprep(metricName, '[^A-Za-z0-9]', '');
            if strlength(string(shortName)) > 10
                shortName = char(extractBefore(string(shortName), 11));
            end
    end
end

function T = local_make_runinfo_table(cfg, nFile, nChan, doParallel, matFile, xlsxFile)
    bands = strings(cfg.nBand, 1);
    for iBand = 1:cfg.nBand
        bName = cfg.band_names{iBand};
        bRange = cfg.EEG_bands.(bName);
        bands(iBand) = sprintf('%s=[%g %g]Hz', bName, bRange(1), bRange(2));
    end

    Parameter = [ ...
        "Timestamp"; "MATLABVersion"; "InputFolder"; "NFiles"; "NChannels"; ...
        "ExpectedSRate"; "EnforceSRate"; "MSStatsIndex"; "NMicrostateClasses"; ...
        "Estimator"; "PrimaryMetric"; "Pooling"; "ReferenceWindowSecForQC"; ...
        "FrequencyBands"; "ParallelUsed"; "AllowExtraChannels"; ...
        "SaveAuxiliaryMetricsInMAT"; "WriteAuxiliaryMetricSheets"; ...
        "ExcelFile"; "MatFile"; "RandomSampling"; "RNGSeed" ];

    Value = [ ...
        string(cfg.timestamp); string(version); string(cfg.inputDir); string(nFile); string(nChan); ...
        string(cfg.expectedSRate); string(cfg.enforceSRate); string(cfg.ms_num); string(cfg.ms_num); ...
        "pooled unbiased PLI^2"; string(cfg.primaryMetric); ...
        "all microstate-labelled phase samples pooled; no window-level estimation"; ...
        string(cfg.referenceWindowSecForQC); strjoin(bands, '; '); string(doParallel); ...
        string(cfg.allowExtraChannels); string(cfg.saveAuxiliaryMetricsInMAT); ...
        string(cfg.writeAuxiliaryMetricSheets); string(xlsxFile); string(matFile); ...
        "none"; "not applicable" ];

    T = table(Parameter, Value);
end

% Boundary-extended Hilbert transform adapted from PadSignal / PaddedHilbert by
% Nathanael Yoder (2009, MATLAB Central #25503 and #25505).
% See THIRD_PARTY_NOTICES.md for the respective three- and two-clause BSD notices.
function hil = local_padded_hilbert(y)
    validateattributes(y, {'numeric'}, {'vector', 'real', 'finite', 'nonempty'}, mfilename, 'y');

    wasRow = isrow(y);
    if wasRow
        y = y(:);
    end

    [extended, nAdded] = local_pad_signal(y);
    hilExtended = local_fft_hilbert_component(extended);
    hil = real(hilExtended(1:end - nAdded));

    if wasRow
        hil = hil.';
    end
end

function hil = local_fft_hilbert_component(s)
    s = s(:);
    S = fft(s);
    n = numel(s);
    nyq = floor(n / 2 + 1);

    if 2 * fix(n / 2) == n
        S = [0; -1i * S(2:nyq-1); 0; 1i * S(nyq+1:end)];
    else
        S = [0; -1i * S(2:nyq); 1i * S(nyq+1:end)];
    end

    hil = ifft(S);
end

function [padded, nAdded] = local_pad_signal(y)
    validateattributes(y, {'numeric'}, {'vector', 'real', 'finite', 'nonempty'}, mfilename, 'y');

    wasRow = isrow(y);
    if wasRow
        y = y(:);
    end

    nPoints = numel(y);
    if nPoints < 3
        error('local_pad_signal requires at least 3 samples.');
    end

    endSlope = y(nPoints) - y(nPoints - 1);
    nextPoint = y(nPoints) + endSlope;
    endInds = local_fast_crossing(y, nextPoint);
    if isempty(endInds)
        nAddEnd = nPoints - 1;
    else
        nAddEnd = local_match_slope(y, endInds, -endSlope);
    end

    startSlope = y(1) - y(2);
    zPoint = y(1) + startSlope;
    startInds = local_fast_crossing(y(1:nAddEnd), zPoint);
    if isempty(startInds)
        nAddStart = 2;
    else
        nAddStart = local_match_slope(y(1:nAddEnd), startInds, startSlope) + 1;
    end

    if nAddStart > nAddEnd
        nAddStart = 2;
        nAddEnd = nPoints - 1;
    end

    padded = [y; y(nAddEnd:-1:nAddStart)];
    nAdded = nAddEnd - nAddStart + 1;

    if wasRow
        padded = padded.';
    end
end

function ind = local_fast_crossing(s, level)
    s = s - level;
    s2 = s(1:end-1) .* s(2:end);
    ind = find(s2 < 0);
end

function outInd = local_match_slope(y, inds, slope)
    inds(inds == numel(y)) = [];
    if isempty(inds)
        outInd = max(1, numel(y) - 1);
        return;
    end
    slopes = y(inds + 1) - y(inds);
    [~, idx] = min(abs(slopes - slope));
    outInd = inds(idx);
end

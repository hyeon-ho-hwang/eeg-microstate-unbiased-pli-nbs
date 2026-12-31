function cfg = run_microstate_pli_npcnbs(rootDir, nPerm, nChannels)
% run_microstate_pli_npcnbs.m
% Education-adjusted permutation GLM pipeline for resting-state EEG microstate
% temporal parameters (Benjamini-Hochberg FDR) and microstate-dependent PLI
% networks using hierarchical Network-Based Statistic (Zalesky et al., 2010) with
% Fisher nonparametric combination and synchronized Freedman-Lane max-T FWER control.

cfg = struct();

if nargin < 1, rootDir = fullfile('data', 'study_root'); end
if nargin < 2, nPerm = 10000; end
if nargin < 3, nChannels = 62; end
validateattributes(nPerm, {'double'}, {'scalar','integer','positive','finite'});
validateattributes(nChannels, {'double'}, {'scalar','integer','>=',2,'finite'});
cfg.rootDir = char(rootDir);
cfg.expectedChannels = nChannels;
if nPerm ~= 10000 || nChannels ~= 62
    warning('Microstate:NonStudySettings', 'Using non-study settings with %d permutations and %d channels.', nPerm, nChannels);
end

cfg.demographicFile  = fullfile(cfg.rootDir, 'demographic_data.xlsx');
cfg.demographicSheet = 'demographic';

cfg.pliFiles = struct();
cfg.pliFiles.HC  = fullfile(cfg.rootDir, 'microstate_PLI_pooledUnbiasedPLI2_HC.xlsx');
cfg.pliFiles.MDD = fullfile(cfg.rootDir, 'microstate_PLI_pooledUnbiasedPLI2_MDD.xlsx');
cfg.pliFiles.BD  = fullfile(cfg.rootDir, 'microstate_PLI_pooledUnbiasedPLI2_BD.xlsx');
cfg.pliFiles.SZ  = fullfile(cfg.rootDir, 'microstate_PLI_pooledUnbiasedPLI2_SZ.xlsx');

cfg.groupOrder  = {'HC', 'MDD', 'BD', 'SZ'};
cfg.groupCodes  = [0, 1, 2, 3];
cfg.stateLabels = {'A', 'B', 'C', 'D', 'E'};

cfg.alphaFDR   = 0.05;
cfg.alphaFWER  = 0.05;
cfg.randomSeed = 20260510;

cfg.micro = struct();
cfg.micro.run = true;
cfg.micro.nPerm = nPerm;
cfg.micro.runPairwise = true;
cfg.micro.pairwiseOnlyIfOmnibusFDR = true;
cfg.micro.runDiagnostics = true;
cfg.micro.verbose = true;
cfg.micro.variables = { ...
    'MeanDuration_A', 'MeanDuration_B', 'MeanDuration_C', 'MeanDuration_D', 'MeanDuration_E', ...
    'MeanOccurrence_A', 'MeanOccurrence_B', 'MeanOccurrence_C', 'MeanOccurrence_D', 'MeanOccurrence_E', ...
    'Coverage_A', 'Coverage_B', 'Coverage_C', 'Coverage_D', 'Coverage_E'};

cfg.pli = struct();
cfg.pli.run = true;
cfg.pli.bands  = {'TH', 'AT', 'BT'};
cfg.pli.states = 1:5;
cfg.pli.nPerm = nPerm;
cfg.pli.componentFormingP = 0.01;
cfg.pli.componentMetric = 'extent';
cfg.pli.combinationMethod = 'fisher';

cfg.pli.runOmnibusMaskPosthoc = true;

cfg.pli.componentLocalizationOutput = 'significant_only';
cfg.pli.edgeLocalizationOutput = 'significant_only';
cfg.pli.verbose = true;

stamp = char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
cfg.outputDir = fullfile(cfg.rootDir, 'EEG_MS_PLI_NPC_results', stamp);
cfg.outputWorkbook = fullfile(cfg.outputDir, 'EEG_MS_PLI_NPC_results.xlsx');
cfg.outputReportFile = fullfile(cfg.outputDir, 'EEG_MS_PLI_NPC_report.txt');
cfg.outputMatFile = fullfile(cfg.outputDir, 'EEG_MS_PLI_NPC_results.mat');

priorRng = rng;
restoreRng = onCleanup(@() rng(priorRng));
rng(cfg.randomSeed, 'twister');
checkRequiredFiles(cfg);
checkDistributionFunctions();

fprintf('\n============================================================\n');
fprintf('Integrated EEG microstate and PLI statistics pipeline started\n');
fprintf('Output directory: %s\n', cfg.outputDir);
fprintf('Random seed: %d\n', cfg.randomSeed);
fprintf('============================================================\n\n');

demographicTable = readTablePreserve(cfg.demographicFile, cfg.demographicSheet);
demographicColumns = getDemographicColumns(demographicTable);

demoInfo = struct();
demoInfo.ID = analysisKeys(demographicTable.(demographicColumns.ID));
demoInfo.Group     = toNumericVector(demographicTable.(demographicColumns.Group));
demoInfo.Education = toNumericVector(demographicTable.(demographicColumns.Education));

if any(~ismember(demoInfo.Group, cfg.groupCodes))
    error('The demographic Group column contains invalid values.');
end
if any(~isfinite(demoInfo.Education) | demoInfo.Education < 0)
    error('The demographic Education column contains invalid values.');
end

fprintf('Loaded demographic data: n = %d\n', height(demographicTable));
printGroupCounts(demoInfo.Group, cfg);

microResults = [];
microPairwiseResults = [];
microDiagnostics = [];
microOmnibusTable = table();
microPairwiseTable = table();
microDiagnosticsTable = table();

if cfg.micro.run
    fprintf('\n============================================================\n');
    fprintf('PART 1. Microstate parameter permutation ANCOVA\n');
    fprintf('Variables: %d\n', numel(cfg.micro.variables));
    fprintf('Permutation count: %d\n', cfg.micro.nPerm);
    fprintf('============================================================\n\n');

    [microResults, microPairwiseResults, microDiagnostics, ...
        microOmnibusTable, microPairwiseTable, microDiagnosticsTable] = ...
        runMicrostateParameterPipeline(demographicTable, demographicColumns, cfg);
end

pliResults = struct();
pliTables = struct();

if cfg.pli.run
    fprintf('\n============================================================\n');
    fprintf('PART 2. Microstate-dependent PLI band-level NPC/NBS analysis\n');
    fprintf('Permutation count: %d\n', cfg.pli.nPerm);
    fprintf('Component-forming threshold: edge-wise uncorrected p < %.4f\n', cfg.pli.componentFormingP);
    fprintf('Component metric: %s\n', cfg.pli.componentMetric);
    fprintf('Omnibus family: frequency bands, corrected by synchronized max-T FWER\n');
    fprintf('Post-hoc family: omnibus-defined component/edge mask pairwise GLM\n');
    fprintf('============================================================\n\n');

    [pliResults, pliTables] = runPLIBandNPCNBSPipeline(cfg, demoInfo);
end

if isfolder(cfg.outputDir), error('The statistical output directory already exists.'); end
mkdir(cfg.outputDir);

writeTableSheet(cfg.outputWorkbook, microOmnibusTable, 'MSParamOmnibus');
writeTableSheet(cfg.outputWorkbook, microPairwiseTable, 'MSParamPairwise');
writeTableSheet(cfg.outputWorkbook, microDiagnosticsTable, 'MSParamDiagnostics');

if cfg.pli.run
    writeTableSheet(cfg.outputWorkbook, pliTables.bandOmnibus, 'PLIBandOmnibus');
    writeTableSheet(cfg.outputWorkbook, pliTables.stateOmnibus, 'PLIStateLocalization');
    writeTableSheet(cfg.outputWorkbook, pliTables.componentOmnibus, 'PLIComponentLocalization');
    writeTableSheet(cfg.outputWorkbook, pliTables.edgeOmnibus, 'PLIEdgeLocalization');
    writeTableSheet(cfg.outputWorkbook, pliTables.componentMaskPosthoc, 'PLIComponentMaskPosthoc');
    writeTableSheet(cfg.outputWorkbook, pliTables.edgeMaskPosthoc, 'PLIEdgeMaskPosthoc');
    writeTableSheet(cfg.outputWorkbook, makeAnalysisDecisionTable(), 'AnalysisNotes');
end

writeIntegratedManuscriptReport(cfg.outputReportFile, cfg, microResults, microPairwiseResults, pliTables);

save(cfg.outputMatFile, ...
    'cfg', 'microResults', 'microPairwiseResults', 'microDiagnostics', ...
    'microOmnibusTable', 'microPairwiseTable', 'microDiagnosticsTable', ...
    'pliResults', 'pliTables', '-v7.3');

fprintf('\n============================================================\n');
fprintf('Integrated analysis complete.\n');
fprintf('Result workbook:\n  %s\n', cfg.outputWorkbook);
fprintf('Summary report:\n  %s\n', cfg.outputReportFile);
fprintf('Reproducibility MAT file:\n  %s\n', cfg.outputMatFile);
fprintf('============================================================\n');
end

function writeTableSheet(workbookFile, T, sheetName)
    if isempty(T) || height(T) == 0
        T = table("No rows generated for this analysis branch.", 'VariableNames', {'Status'});
    end
    writetable(T, workbookFile, 'Sheet', sheetName);
end

function checkRequiredFiles(cfg)
    if ~isfile(cfg.demographicFile)
        error('Demographic file not found: %s', cfg.demographicFile);
    end
    if isfield(cfg, 'pli') && cfg.pli.run
        for i = 1:numel(cfg.groupOrder)
            g = cfg.groupOrder{i};
            if ~isfield(cfg.pliFiles, g)
                error('Missing cfg.pliFiles field for group %s.', g);
            end
            if ~isfile(cfg.pliFiles.(g))
                error('PLI file for group %s not found: %s', g, cfg.pliFiles.(g));
            end
        end
    end
end

function checkDistributionFunctions()
    needed = {'fcdf', 'finv', 'tcdf', 'tinv'};
    for i = 1:numel(needed)
        if exist(needed{i}, 'file') ~= 2
            error(['Required function %s was not found. ', ...
                   'Install/enable Statistics and Machine Learning Toolbox, ', ...
                   'or replace these calls with equivalent distribution functions.'], needed{i});
        end
    end
end

function T = readTablePreserve(fileName, sheetName)
    if nargin < 2 || isempty(sheetName)
        try
            T = readtable(fileName, 'VariableNamingRule', 'preserve');
        catch
            T = readtable(fileName, 'PreserveVariableNames', true);
        end
    else
        try
            T = readtable(fileName, 'Sheet', sheetName, 'VariableNamingRule', 'preserve');
        catch
            T = readtable(fileName, 'Sheet', sheetName, 'PreserveVariableNames', true);
        end
    end
end

function cols = getDemographicColumns(T)
    cols = struct();
    cols.ID        = findColumn(T, {'ID'});
    cols.Group     = findColumn(T, {'Group'});
    cols.Education = findColumn(T, {'Education'});
end

function colName = findColumn(T, candidates)
    names = string(T.Properties.VariableNames);
    normNames = normalizeColumnNames(names);
    for i = 1:numel(candidates)
        cand = string(candidates{i});
        normCand = normalizeColumnNames(cand);
        idx = find(normNames == normCand);
        if numel(idx) > 1
            error('Ambiguous input column name: %s.', cand);
        end
        if ~isempty(idx)
            colName = char(names(idx));
            return;
        end
    end
    error('Could not find one of the expected columns: %s', strjoin(string(candidates), ', '));
end

function out = normalizeColumnNames(x)
    out = lower(regexprep(string(x), '[^A-Za-z0-9]', ''));
end

function x = toNumericVector(v)
    if isnumeric(v)
        x = double(v(:));
    elseif iscell(v)
        x = str2double(strtrim(string(v(:))));
    elseif isstring(v) || ischar(v) || iscategorical(v)
        x = str2double(strtrim(string(v(:))));
    else
        x = str2double(strtrim(string(v(:))));
    end
end

function keys = analysisKeys(v)
    keys = strtrim(string(v(:)));
    if any(ismissing(keys)) || any(cellfun(@isempty, regexp(cellstr(keys), '^[A-Za-z][A-Za-z0-9_-]*$', 'once')))
        error('Microstate:InvalidID', 'Use nonempty pseudonyms starting with a letter.');
    end
    if numel(unique(lower(keys))) ~= numel(keys)
        error('Microstate:DuplicateID', 'Each study pseudonym must occur once per table.');
    end
end

function printGroupCounts(groupVec, cfg)
    fprintf('Group counts in demographic data:\n');
    for i = 1:numel(cfg.groupOrder)
        fprintf('  %s (code %d): n = %d\n', cfg.groupOrder{i}, cfg.groupCodes(i), sum(groupVec == cfg.groupCodes(i)));
    end
end

function z = zscoreSafe(x)
    x = double(x(:));
    ok = ~isnan(x);
    sx = std(x(ok), 0);
    if sx <= eps
        error('Covariate has zero variance in the analyzed sample.');
    end
    z = (x - mean(x(ok))) ./ sx;
end

function X = buildFullDesign(groupVec, eduVec)
    groupVec = double(groupVec(:));
    eduZ = zscoreSafe(eduVec(:));
    X = [ones(numel(groupVec),1), ...
         double(groupVec == 1), ...
         double(groupVec == 2), ...
         double(groupVec == 3), ...
         eduZ];
end

function contrasts = getPairwiseContrasts()
    contrasts = struct('Name', {}, 'Vector', {}, 'Group1', {}, 'Group2', {});

    contrasts(1).Name   = 'HC_vs_MDD';
    contrasts(1).Vector = [0 -1 0 0 0];
    contrasts(1).Group1 = 'HC';
    contrasts(1).Group2 = 'MDD';

    contrasts(2).Name   = 'HC_vs_BD';
    contrasts(2).Vector = [0 0 -1 0 0];
    contrasts(2).Group1 = 'HC';
    contrasts(2).Group2 = 'BD';

    contrasts(3).Name   = 'HC_vs_SZ';
    contrasts(3).Vector = [0 0 0 -1 0];
    contrasts(3).Group1 = 'HC';
    contrasts(3).Group2 = 'SZ';

    contrasts(4).Name   = 'MDD_vs_BD';
    contrasts(4).Vector = [0 1 -1 0 0];
    contrasts(4).Group1 = 'MDD';
    contrasts(4).Group2 = 'BD';

    contrasts(5).Name   = 'MDD_vs_SZ';
    contrasts(5).Vector = [0 1 0 -1 0];
    contrasts(5).Group1 = 'MDD';
    contrasts(5).Group2 = 'SZ';

    contrasts(6).Name   = 'BD_vs_SZ';
    contrasts(6).Vector = [0 0 1 -1 0];
    contrasts(6).Group1 = 'BD';
    contrasts(6).Group2 = 'SZ';
end

function label = directionFromBeta(betaValue, group1, group2)
    if betaValue > 0
        label = sprintf('%s > %s', group1, group2);
    elseif betaValue < 0
        label = sprintf('%s < %s', group1, group2);
    else
        label = sprintf('%s = %s', group1, group2);
    end
end

function [q, significant] = bhFDR(p, alpha)
    p = p(:);
    p(isnan(p)) = 1;
    m = numel(p);
    [ps, order] = sort(p, 'ascend');
    qSorted = ps .* m ./ (1:m)';
    qSorted = flipud(cummin(flipud(qSorted)));
    qSorted(qSorted > 1) = 1;
    q = nan(size(p));
    q(order) = qSorted;
    significant = q <= alpha;
end

function [microResults, microPairwiseResults, microDiagnostics, omniTable, pairTable, diagTable] = runMicrostateParameterPipeline(demo, demoCols, cfg)
    [Y, varNames] = extractMicrostateMatrix(demo, cfg.micro.variables);
    groupVec = toNumericVector(demo.(demoCols.Group));
    eduVec = toNumericVector(demo.(demoCols.Education));

    validateMicrostateData(Y, groupVec, eduVec, varNames, cfg);

    microResults = runMicroOmnibusPermutation(Y, varNames, groupVec, eduVec, cfg);
    omniP = [microResults.PPermutation]';
    [omniQ, omniSig] = bhFDR(omniP, cfg.alphaFDR);
    for i = 1:numel(microResults)
        microResults(i).QFDR = omniQ(i);
        microResults(i).FDRSignificant = omniSig(i);
    end

    if cfg.micro.runDiagnostics
        microDiagnostics = runMicroDiagnostics(Y, varNames, groupVec, eduVec, cfg);
    else
        microDiagnostics = [];
    end

    if cfg.micro.runPairwise
        if cfg.micro.pairwiseOnlyIfOmnibusFDR
            varIdx = find(omniSig);
        else
            varIdx = 1:numel(varNames);
        end

        if isempty(varIdx)
            microPairwiseResults = [];
        else
            microPairwiseResults = runMicroPairwisePermutation(Y(:, varIdx), varNames(varIdx), groupVec, eduVec, cfg, microResults(varIdx));
            pairP = [microPairwiseResults.PPermutation]';
            [pairQ, pairSig] = bhFDR(pairP, cfg.alphaFDR);
            for i = 1:numel(microPairwiseResults)
                microPairwiseResults(i).QFDR = pairQ(i);
                microPairwiseResults(i).FDRSignificant = pairSig(i);
            end
        end
    else
        microPairwiseResults = [];
    end

    omniTable = makeMicroOmnibusTable(microResults);
    pairTable = makeMicroPairwiseTable(microPairwiseResults);
    diagTable = makeMicroDiagnosticsTable(microDiagnostics);

    fprintf('\nMicrostate parameter omnibus FDR-significant variables: %d / %d\n', ...
        sum([microResults.FDRSignificant]), numel(microResults));
    if ~isempty(microPairwiseResults)
        if cfg.micro.pairwiseOnlyIfOmnibusFDR
            fprintf('Microstate pairwise mode: omnibus-FDR-gated. Tests performed only for omnibus-FDR significant variables.\n');
        else
            fprintf('Microstate pairwise mode: exploratory all-variable. Tests performed for all variables.\n');
        end
        fprintf('Microstate parameter pairwise FDR-significant tests: %d / %d\n', ...
            sum([microPairwiseResults.FDRSignificant]), numel(microPairwiseResults));
    end
end

function [Y, varNames] = extractMicrostateMatrix(demo, requestedVars)
    varNames = strings(numel(requestedVars), 1);
    Y = nan(height(demo), numel(requestedVars));
    for j = 1:numel(requestedVars)
        col = findColumn(demo, requestedVars(j));
        varNames(j) = string(requestedVars{j});
        Y(:, j) = toNumericVector(demo.(col));
    end
end

function validateMicrostateData(Y, groupVec, eduVec, varNames, cfg)
    if ~isreal(Y) || any(Y(:) <= 0) || any(abs(sum(Y(:,11:15),2) - 100) > 0.05)
        error('Expected positive durations and rates, with percentage coverage summing to 100 per row.');
    end
    if any(abs(Y(:,1:5) .* Y(:,6:10) / 10 - Y(:,11:15)) > 0.05, 'all')
        error('Microstate:Units', 'Use durations in ms, labeled-time rates in Hz and percent coverage from the same runs.');
    end
    if size(Y,1) ~= numel(groupVec) || size(Y,1) ~= numel(eduVec)
        error('Microstate parameter data dimension mismatch.');
    end
    if any(~isfinite(groupVec)) || any(~isfinite(eduVec))
        error('Missing or non-finite Group or Education value found in demographic data.');
    end
    if any(~ismember(groupVec, cfg.groupCodes))
        badCodes = unique(groupVec(~ismember(groupVec, cfg.groupCodes)));
        error('Unexpected group code(s) found in microstate parameter data: %s', mat2str(badCodes(:)'));
    end
    for j = 1:size(Y,2)
        if any(~isfinite(Y(:,j)))
            error('Missing or non-finite value found in microstate parameter variable: %s', varNames(j));
        end
        if max(Y(:,j)) == min(Y(:,j))
            error('Microstate parameter variable has zero variance: %s', varNames(j));
        end
    end
    for i = 1:numel(cfg.groupCodes)
        if ~any(groupVec == cfg.groupCodes(i))
            error('Group code %d has no observations in microstate parameter data.', cfg.groupCodes(i));
        end
    end
end

function results = runMicroOmnibusPermutation(Y, varNames, groupVec, eduVec, cfg)
    X = buildFullDesign(groupVec, eduVec);
    Z = [ones(size(Y,1),1), zscoreSafe(eduVec)];
    C = [0 1 0 0 0;
         0 0 1 0 0;
         0 0 0 1 0];

    model = prepareGLM(X, C);
    [Fobs, pParam, df1, df2, partialEta2, mse, Bfull] = computeOmnibusF(Y, model);
    adjMeans = computeAdjustedGroupMeans(Bfull);

    Bz = Z \ Y;
    YhatZ = Z * Bz;
    Rz = Y - YhatZ;

    n = size(Y,1);
    m = size(Y,2);
    geCount = zeros(1,m);

    if cfg.micro.verbose
        fprintf('Microstate omnibus GLM: df1=%d, df2=%d, variables=%d\n', df1, df2, m);
    end

    for p = 1:cfg.micro.nPerm
        idx = randperm(n);
        Yperm = YhatZ + Rz(idx, :);
        Fperm = computeOmnibusF(Yperm, model);
        geCount = geCount + double(Fperm >= Fobs);

        if cfg.micro.verbose && (mod(p, 1000) == 0 || p == cfg.micro.nPerm)
            fprintf('Microstate omnibus permutations: %d / %d\n', p, cfg.micro.nPerm);
        end
    end

    pPerm = (1 + geCount) ./ (cfg.micro.nPerm + 1);

    results = repmat(emptyMicroOmnibusResult(), m, 1);
    counts = groupCounts(groupVec, cfg);
    for j = 1:m
        r = emptyMicroOmnibusResult();
        r.Variable = varNames(j);
        r.NSubjects = n;
        r.N_HC = counts(1);
        r.N_MDD = counts(2);
        r.N_BD = counts(3);
        r.N_SZ = counts(4);
        r.DF1 = df1;
        r.DF2 = df2;
        r.F = Fobs(j);
        r.PParametric = pParam(j);
        r.PPermutation = pPerm(j);
        r.QFDR = NaN;
        r.FDRSignificant = false;
        r.PartialEta2 = partialEta2(j);
        r.MSE = mse(j);
        r.AdjMean_HC = adjMeans(1,j);
        r.AdjMean_MDD = adjMeans(2,j);
        r.AdjMean_BD = adjMeans(3,j);
        r.AdjMean_SZ = adjMeans(4,j);
        results(j) = r;
    end
end

function results = runMicroPairwisePermutation(Y, varNames, groupVec, eduVec, cfg, relatedOmnibusResults)
    X = buildFullDesign(groupVec, eduVec);
    contrasts = getPairwiseContrasts();
    n = size(Y,1);
    m = size(Y,2);
    dfStore = NaN;

    totalTests = numel(contrasts) * m;
    results = repmat(emptyMicroPairwiseResult(), totalTests, 1);
    outIdx = 0;

    for cidx = 1:numel(contrasts)
        contrast = contrasts(cidx);
        [model, Z] = reparameterizeDesignForContrast(X, contrast.Vector(:)');
        [tObs, betaContrast, pParam, df, mse] = computeTForFirstRegressor(Y, model);
        dfStore = df;

        Bz = Z \ Y;
        YhatZ = Z * Bz;
        Rz = Y - YhatZ;
        geCount = zeros(1,m);

        if cfg.micro.verbose
            fprintf('Microstate pairwise %s: df=%d, variables=%d\n', contrast.Name, df, m);
        end

        for p = 1:cfg.micro.nPerm
            idx = randperm(n);
            Yperm = YhatZ + Rz(idx, :);
            tPerm = computeTForFirstRegressor(Yperm, model);
            geCount = geCount + double(abs(tPerm) >= abs(tObs));

            if cfg.micro.verbose && (mod(p, 1000) == 0 || p == cfg.micro.nPerm)
                fprintf('Microstate pairwise %s permutations: %d / %d\n', contrast.Name, p, cfg.micro.nPerm);
            end
        end

        pPerm = (1 + geCount) ./ (cfg.micro.nPerm + 1);
        J = 1 - 3 / (4*df - 1);
        hedgesG = J .* betaContrast ./ sqrt(mse);

        for j = 1:m
            outIdx = outIdx + 1;
            r = emptyMicroPairwiseResult();
            r.Variable = varNames(j);
            r.ContrastName = string(contrast.Name);
            r.Group1 = string(contrast.Group1);
            r.Group2 = string(contrast.Group2);
            r.NSubjects = n;
            r.DF = df;
            r.T = tObs(j);
            r.PParametric = pParam(j);
            r.PPermutation = pPerm(j);
            r.QFDR = NaN;
            r.FDRSignificant = false;
            r.AdjustedDifference_Group1MinusGroup2 = betaContrast(j);
            r.HedgesG = hedgesG(j);
            r.Direction = string(directionFromBeta(betaContrast(j), contrast.Group1, contrast.Group2));
            r.MSE = mse(j);
            r.OmnibusPermutationP = relatedOmnibusResults(j).PPermutation;
            r.OmnibusFDRQ = relatedOmnibusResults(j).QFDR;
            r.OmnibusFDRSignificant = relatedOmnibusResults(j).FDRSignificant;
            results(outIdx) = r;
        end
    end

    if outIdx ~= totalTests || isnan(dfStore)
        error('Internal error in pairwise microstate result assembly.');
    end
end

function diagnostics = runMicroDiagnostics(Y, varNames, groupVec, eduVec, cfg)
    Xfull = buildFullDesign(groupVec, eduVec);
    eduZ = zscoreSafe(eduVec);
    d1 = double(groupVec(:) == 1);
    d2 = double(groupVec(:) == 2);
    d3 = double(groupVec(:) == 3);
    Xint = [Xfull, d1 .* eduZ, d2 .* eduZ, d3 .* eduZ];
    Cint = [0 0 0 0 0 1 0 0;
            0 0 0 0 0 0 1 0;
            0 0 0 0 0 0 0 1];

    model = prepareGLM(Xint, Cint);
    [Fint, pIntParam, df1int, df2int] = computeOmnibusF(Y, model);

    Z = Xfull;
    Bz = Z \ Y;
    YhatZ = Z * Bz;
    Rz = Y - YhatZ;
    n = size(Y,1);
    m = size(Y,2);
    geCount = zeros(1,m);

    if cfg.micro.verbose
        fprintf('Microstate diagnostics: Group x Education interaction permutation test\n');
    end

    for p = 1:cfg.micro.nPerm
        idx = randperm(n);
        Yperm = YhatZ + Rz(idx, :);
        Fperm = computeOmnibusF(Yperm, model);
        geCount = geCount + double(Fperm >= Fint);

        if cfg.micro.verbose && (mod(p, 1000) == 0 || p == cfg.micro.nPerm)
            fprintf('Microstate diagnostics permutations: %d / %d\n', p, cfg.micro.nPerm);
        end
    end
    pIntPerm = (1 + geCount) ./ (cfg.micro.nPerm + 1);

    B = Xfull \ Y;
    R = Y - Xfull * B;
    [bfF, bfP, bfDF1, bfDF2] = brownForsytheResidualTest(R, groupVec);

    [resSkew, resExcessKurt, maxAbsStdResid, jbH, jbP] = residualNormalityDiagnostics(R, Xfull);

    diagnostics = repmat(emptyMicroDiagnosticResult(), m, 1);
    for j = 1:m
        d = emptyMicroDiagnosticResult();
        d.Variable = varNames(j);
        d.Interaction_DF1 = df1int;
        d.Interaction_DF2 = df2int;
        d.GroupByEducation_F = Fint(j);
        d.GroupByEducation_PParametric = pIntParam(j);
        d.GroupByEducation_PPermutation = pIntPerm(j);
        d.BrownForsythe_DF1 = bfDF1;
        d.BrownForsythe_DF2 = bfDF2;
        d.BrownForsythe_F = bfF(j);
        d.BrownForsythe_P = bfP(j);
        d.ResidualSkewness = resSkew(j);
        d.ResidualExcessKurtosis = resExcessKurt(j);
        d.MaxAbsStandardizedResidual = maxAbsStdResid(j);
        d.JarqueBera_H = jbH(j);
        d.JarqueBera_P = jbP(j);
        diagnostics(j) = d;
    end
end

function means = computeAdjustedGroupMeans(B)
    L = [1 0 0 0 0;
         1 1 0 0 0;
         1 0 1 0 0;
         1 0 0 1 0];
    means = L * B;
end

function counts = groupCounts(groupVec, cfg)
    counts = zeros(1, numel(cfg.groupCodes));
    for i = 1:numel(cfg.groupCodes)
        counts(i) = sum(groupVec == cfg.groupCodes(i));
    end
end

function [bfF, bfP, df1, df2] = brownForsytheResidualTest(R, groupVec)
    groups = unique(groupVec(:))';
    n = size(R,1);
    m = size(R,2);
    k = numel(groups);
    df1 = k - 1;
    df2 = n - k;
    Z = nan(n,m);
    for gi = 1:k
        idx = groupVec == groups(gi);
        medR = median(R(idx,:), 1);
        Z(idx,:) = abs(R(idx,:) - medR);
    end
    bfF = nan(1,m);
    bfP = nan(1,m);
    for j = 1:m
        [bfF(j), bfP(j)] = oneWayFTest(Z(:,j), groupVec);
    end
end

function [resSkew, resExcessKurt, maxAbsStdResid, jbH, jbP] = residualNormalityDiagnostics(R, X)
    n = size(R,1);
    m = size(R,2);
    df = n - rank(X);
    mse = sum(R.^2, 1) ./ df;
    stdResid = R ./ sqrt(mse);
    maxAbsStdResid = max(abs(stdResid), [], 1);

    resSkew = nan(1,m);
    resExcessKurt = nan(1,m);
    jbH = false(1,m);
    jbP = nan(1,m);

    for j = 1:m
        r = R(:,j);
        r = r - mean(r);
        sd = sqrt(mean(r.^2));
        if sd > eps
            z = r ./ sd;
            resSkew(j) = mean(z.^3);
            resExcessKurt(j) = mean(z.^4) - 3;

            jbStat = (numel(z) / 6) * (resSkew(j)^2 + (resExcessKurt(j)^2) / 4);
            jbP(j) = exp(-jbStat / 2);
            jbH(j) = jbP(j) < 0.05;
        end
    end
end

function [F, p] = oneWayFTest(y, groupVec)
    y = double(y(:));
    groupVec = groupVec(:);
    groups = unique(groupVec)';
    k = numel(groups);
    n = numel(y);
    grand = mean(y);
    ssb = 0;
    ssw = 0;
    for gi = 1:k
        idx = groupVec == groups(gi);
        yg = y(idx);
        mg = mean(yg);
        ssb = ssb + numel(yg) * (mg - grand)^2;
        ssw = ssw + sum((yg - mg).^2);
    end
    df1 = k - 1;
    df2 = n - k;
    F = (ssb/df1) / (ssw/df2);
    p = fcdf(F, df1, df2, 'upper');
end

function out = emptyMicroOmnibusResult()
    out = struct( ...
        'Variable', "", ...
        'NSubjects', NaN, ...
        'N_HC', NaN, ...
        'N_MDD', NaN, ...
        'N_BD', NaN, ...
        'N_SZ', NaN, ...
        'DF1', NaN, ...
        'DF2', NaN, ...
        'F', NaN, ...
        'PParametric', NaN, ...
        'PPermutation', NaN, ...
        'QFDR', NaN, ...
        'FDRSignificant', false, ...
        'PartialEta2', NaN, ...
        'MSE', NaN, ...
        'AdjMean_HC', NaN, ...
        'AdjMean_MDD', NaN, ...
        'AdjMean_BD', NaN, ...
        'AdjMean_SZ', NaN);
end

function out = emptyMicroPairwiseResult()
    out = struct( ...
        'Variable', "", ...
        'ContrastName', "", ...
        'Group1', "", ...
        'Group2', "", ...
        'NSubjects', NaN, ...
        'DF', NaN, ...
        'T', NaN, ...
        'PParametric', NaN, ...
        'PPermutation', NaN, ...
        'QFDR', NaN, ...
        'FDRSignificant', false, ...
        'AdjustedDifference_Group1MinusGroup2', NaN, ...
        'HedgesG', NaN, ...
        'Direction', "", ...
        'MSE', NaN, ...
        'OmnibusPermutationP', NaN, ...
        'OmnibusFDRQ', NaN, ...
        'OmnibusFDRSignificant', false);
end

function out = emptyMicroDiagnosticResult()
    out = struct( ...
        'Variable', "", ...
        'Interaction_DF1', NaN, ...
        'Interaction_DF2', NaN, ...
        'GroupByEducation_F', NaN, ...
        'GroupByEducation_PParametric', NaN, ...
        'GroupByEducation_PPermutation', NaN, ...
        'BrownForsythe_DF1', NaN, ...
        'BrownForsythe_DF2', NaN, ...
        'BrownForsythe_F', NaN, ...
        'BrownForsythe_P', NaN, ...
        'ResidualSkewness', NaN, ...
        'ResidualExcessKurtosis', NaN, ...
        'MaxAbsStandardizedResidual', NaN, ...
        'JarqueBera_H', NaN, ...
        'JarqueBera_P', NaN);
end

function T = makeMicroOmnibusTable(results)
    if isempty(results)
        T = table();
        return;
    end
    n = numel(results);
    T = table();
    T.Variable = strings(n,1);
    T.NSubjects = nan(n,1);
    T.N_HC = nan(n,1);
    T.N_MDD = nan(n,1);
    T.N_BD = nan(n,1);
    T.N_SZ = nan(n,1);
    T.DF1 = nan(n,1);
    T.DF2 = nan(n,1);
    T.F = nan(n,1);
    T.PParametric = nan(n,1);
    T.PPermutation = nan(n,1);
    T.BHFDR_Q_across15 = nan(n,1);
    T.FDRSignificant = false(n,1);
    T.PartialEta2 = nan(n,1);
    T.MSE = nan(n,1);
    T.AdjMean_HC = nan(n,1);
    T.AdjMean_MDD = nan(n,1);
    T.AdjMean_BD = nan(n,1);
    T.AdjMean_SZ = nan(n,1);
    for i = 1:n
        T.Variable(i) = results(i).Variable;
        T.NSubjects(i) = results(i).NSubjects;
        T.N_HC(i) = results(i).N_HC;
        T.N_MDD(i) = results(i).N_MDD;
        T.N_BD(i) = results(i).N_BD;
        T.N_SZ(i) = results(i).N_SZ;
        T.DF1(i) = results(i).DF1;
        T.DF2(i) = results(i).DF2;
        T.F(i) = results(i).F;
        T.PParametric(i) = results(i).PParametric;
        T.PPermutation(i) = results(i).PPermutation;
        T.BHFDR_Q_across15(i) = results(i).QFDR;
        T.FDRSignificant(i) = results(i).FDRSignificant;
        T.PartialEta2(i) = results(i).PartialEta2;
        T.MSE(i) = results(i).MSE;
        T.AdjMean_HC(i) = results(i).AdjMean_HC;
        T.AdjMean_MDD(i) = results(i).AdjMean_MDD;
        T.AdjMean_BD(i) = results(i).AdjMean_BD;
        T.AdjMean_SZ(i) = results(i).AdjMean_SZ;
    end
end

function T = makeMicroPairwiseTable(results)
    if isempty(results)
        T = table();
        return;
    end
    n = numel(results);
    T = table();
    T.Variable = strings(n,1);
    T.ContrastName = strings(n,1);
    T.Group1 = strings(n,1);
    T.Group2 = strings(n,1);
    T.NSubjects = nan(n,1);
    T.DF = nan(n,1);
    T.T = nan(n,1);
    T.PParametric = nan(n,1);
    T.PPermutation = nan(n,1);
    T.BHFDR_Q_acrossPerformedPairwiseTests = nan(n,1);
    T.FDRSignificant = false(n,1);
    T.AdjustedDifference_Group1MinusGroup2 = nan(n,1);
    T.HedgesG = nan(n,1);
    T.Direction = strings(n,1);
    T.MSE = nan(n,1);
    T.OmnibusPermutationP = nan(n,1);
    T.OmnibusFDRQ = nan(n,1);
    T.OmnibusFDRSignificant = false(n,1);
    for i = 1:n
        T.Variable(i) = results(i).Variable;
        T.ContrastName(i) = results(i).ContrastName;
        T.Group1(i) = results(i).Group1;
        T.Group2(i) = results(i).Group2;
        T.NSubjects(i) = results(i).NSubjects;
        T.DF(i) = results(i).DF;
        T.T(i) = results(i).T;
        T.PParametric(i) = results(i).PParametric;
        T.PPermutation(i) = results(i).PPermutation;
        T.BHFDR_Q_acrossPerformedPairwiseTests(i) = results(i).QFDR;
        T.FDRSignificant(i) = results(i).FDRSignificant;
        T.AdjustedDifference_Group1MinusGroup2(i) = results(i).AdjustedDifference_Group1MinusGroup2;
        T.HedgesG(i) = results(i).HedgesG;
        T.Direction(i) = results(i).Direction;
        T.MSE(i) = results(i).MSE;
        T.OmnibusPermutationP(i) = results(i).OmnibusPermutationP;
        T.OmnibusFDRQ(i) = results(i).OmnibusFDRQ;
        T.OmnibusFDRSignificant(i) = results(i).OmnibusFDRSignificant;
    end
end

function T = makeMicroDiagnosticsTable(results)
    if isempty(results)
        T = table();
        return;
    end
    n = numel(results);
    T = table();
    T.Variable = strings(n,1);
    T.Interaction_DF1 = nan(n,1);
    T.Interaction_DF2 = nan(n,1);
    T.GroupByEducation_F = nan(n,1);
    T.GroupByEducation_PParametric = nan(n,1);
    T.GroupByEducation_PPermutation = nan(n,1);
    T.BrownForsythe_DF1 = nan(n,1);
    T.BrownForsythe_DF2 = nan(n,1);
    T.BrownForsythe_F = nan(n,1);
    T.BrownForsythe_P = nan(n,1);
    T.ResidualSkewness = nan(n,1);
    T.ResidualExcessKurtosis = nan(n,1);
    T.MaxAbsStandardizedResidual = nan(n,1);
    T.JarqueBera_H = nan(n,1);
    T.JarqueBera_P = nan(n,1);
    for i = 1:n
        T.Variable(i) = results(i).Variable;
        T.Interaction_DF1(i) = results(i).Interaction_DF1;
        T.Interaction_DF2(i) = results(i).Interaction_DF2;
        T.GroupByEducation_F(i) = results(i).GroupByEducation_F;
        T.GroupByEducation_PParametric(i) = results(i).GroupByEducation_PParametric;
        T.GroupByEducation_PPermutation(i) = results(i).GroupByEducation_PPermutation;
        T.BrownForsythe_DF1(i) = results(i).BrownForsythe_DF1;
        T.BrownForsythe_DF2(i) = results(i).BrownForsythe_DF2;
        T.BrownForsythe_F(i) = results(i).BrownForsythe_F;
        T.BrownForsythe_P(i) = results(i).BrownForsythe_P;
        T.ResidualSkewness(i) = results(i).ResidualSkewness;
        T.ResidualExcessKurtosis(i) = results(i).ResidualExcessKurtosis;
        T.MaxAbsStandardizedResidual(i) = results(i).MaxAbsStandardizedResidual;
        T.JarqueBera_H(i) = results(i).JarqueBera_H;
        T.JarqueBera_P(i) = results(i).JarqueBera_P;
    end
end

function model = prepareGLM(X, C)
    % Factor the fixed design once for the observed data and all permutations.
    [n, k] = size(X);
    if n <= k || rank(X) ~= k || rank(C) ~= size(C,1)
        error('Microstate:Design', 'Require full-rank design and contrasts with positive residual degrees of freedom.');
    end
    [Q, R] = qr(X, 0);
    projected = C / R;
    model.X = X;
    model.solve = R \ Q';
    model.whiten = chol(projected * projected', 'lower') \ C;
    model.df1 = size(C,1);
    model.df2 = n - k;
end

function [B, mse] = fitGLM(Y, model)
    B = model.solve * Y;
    residuals = Y - model.X * B;
    mse = sum(residuals.^2, 1) ./ model.df2;
    if any(~isfinite(mse))
        error('Microstate:ResidualVariance', 'Non-finite residual variance.');
    end
end

function [F, pUnc, df1, df2, partialEta2, mse, B] = computeOmnibusF(Y, model)
    df1 = model.df1;
    df2 = model.df2;
    [B, mse] = fitGLM(Y, model);
    flat = max(Y,[],1) == min(Y,[],1);
    if any(~flat & mse <= eps(max(abs(Y),[],1)).^2 * size(Y,1))
        error('Microstate:ResidualVariance', 'A nonconstant outcome has numerically zero residual variance.');
    end
    effectSS = sum((model.whiten * B).^2,1);
    F = zeros(1,size(Y,2));
    % A constant edge carries no information and must never enter a component.
    F(~flat) = effectSS(~flat) ./ (df1 .* mse(~flat));
    if nargout > 1
        pUnc = fcdf(F, df1, df2, 'upper');
        partialEta2 = (F .* df1) ./ (F .* df1 + df2);
    end
end

function [model, Z] = reparameterizeDesignForContrast(X, c)
    c = c(:)';
    if size(X,2) ~= numel(c)
        error('Contrast vector length does not match the number of design columns.');
    end
    if all(abs(c) < eps)
        error('Contrast vector is all zeros.');
    end

    t1 = c' / (c * c');
    N = null(c);
    T = [t1, N];

    if rank(T) < size(T,1)
        error('Failed to construct full-rank contrast reparameterization.');
    end

    XR = X * T;
    Z = XR(:, 2:end);
    model = prepareGLM(XR, [1, zeros(1,size(Z,2))]);
end

function [t, beta, pUnc, df, mse] = computeTForFirstRegressor(Y, model)
    df = model.df2;
    [B, mse] = fitGLM(Y, model);
    if any(mse <= eps(max(abs(Y),[],1)).^2 * size(Y,1))
        error('Microstate:ResidualVariance', 'Cannot estimate a contrast with zero residual variance.');
    end
    beta = B(1,:);
    t = (model.whiten * B) ./ sqrt(mse);
    if nargout > 1
        pUnc = 2 .* tcdf(abs(t), df, 'upper');
    end
end

function [pliResults, pliTables] = runPLIBandNPCNBSPipeline(cfg, demoInfo)
    [contextData, omnibusContextResults, permutationIndex] = loadAndRunOmnibusContexts(cfg, demoInfo);
    bandOmnibusResults = computeOmnibusBandNPC(omnibusContextResults, cfg);
    omnibusContextResults = assignOmnibusLocalizationPValues(omnibusContextResults, bandOmnibusResults, cfg);

    componentMaskPosthocResults = emptyMaskPosthocResult();
    componentMaskPosthocResults = componentMaskPosthocResults([]);
    edgeMaskPosthocResults = emptyMaskPosthocResult();
    edgeMaskPosthocResults = edgeMaskPosthocResults([]);

    if cfg.pli.runOmnibusMaskPosthoc
        [componentMasks, edgeMasks] = collectOmnibusDefinedPosthocMasks(omnibusContextResults, bandOmnibusResults, cfg);

        if isempty(componentMasks)
            fprintf('\nNo omnibus-significant PLI component masks were available for component-mask post-hoc tests.\n');
        else
            fprintf('\nRunning omnibus-defined component-mask post-hoc tests: %d mask(s) x 6 pairwise contrasts.\n', numel(componentMasks));
            componentMaskPosthocResults = runMaskPairwisePosthoc(componentMasks, contextData, permutationIndex, cfg, 'component');
        end

        if isempty(edgeMasks)
            fprintf('No omnibus-significant PLI edge masks were available for edge-mask post-hoc tests.\n');
        else
            fprintf('Running omnibus-defined edge-mask post-hoc tests: %d edge mask(s) x 6 pairwise contrasts.\n', numel(edgeMasks));
            edgeMaskPosthocResults = runMaskPairwisePosthoc(edgeMasks, contextData, permutationIndex, cfg, 'edge');
        end
    end

    pliTables = struct();
    pliTables.bandOmnibus = makePLIBandOmnibusTable(bandOmnibusResults);
    pliTables.stateOmnibus = makePLIStateOmnibusTable(omnibusContextResults, bandOmnibusResults);
    pliTables.componentOmnibus = makePLIComponentOmnibusTable(omnibusContextResults, bandOmnibusResults, cfg);
    pliTables.edgeOmnibus = makePLIEdgeOmnibusTable(omnibusContextResults, bandOmnibusResults, cfg);
    pliTables.componentMaskPosthoc = makePLIComponentMaskPosthocTable(componentMaskPosthocResults);
    pliTables.edgeMaskPosthoc = makePLIEdgeMaskPosthocTable(edgeMaskPosthocResults);

    pliResults = struct();
    pliResults.contextData = contextData;
    pliResults.omnibusContextResults = omnibusContextResults;
    pliResults.bandOmnibusResults = bandOmnibusResults;
    pliResults.componentMaskPosthocResults = componentMaskPosthocResults;
    pliResults.edgeMaskPosthocResults = edgeMaskPosthocResults;
end

function [contextData, omnibusContextResults, permutationIndex] = loadAndRunOmnibusContexts(cfg, demoInfo)
    nContexts = numel(cfg.pli.bands) * numel(cfg.pli.states);
    contextData = repmat(emptyContextData(), nContexts, 1);
    omnibusContextResults = repmat(emptyOmnibusContextResult(), nContexts, 1);

    referenceSubjectOrder = [];
    referenceEdgeNames = [];
    referenceEdgeNodeIdx = [];
    permutationIndex = [];
    contextIndex = 0;

    for b = 1:numel(cfg.pli.bands)
        bandName = cfg.pli.bands{b};
        for s = cfg.pli.states
            contextIndex = contextIndex + 1;
            stateLabel = cfg.stateLabels{s};
            sheetName = sprintf('%s_MS%d', bandName, s);
            contextLabel = sprintf('MS_%s_%s', stateLabel, bandName);

            fprintf('\n------------------------------------------------------------\n');
            fprintf('[Omnibus context %02d/%02d] %s (sheet: %s)\n', contextIndex, nContexts, contextLabel, sheetName);

            [Y, groupVector, educationVector, subjectID, edgeNames] = loadPLIContextSorted(cfg, demoInfo, sheetName);
            validatePLIContextData(Y, groupVector, educationVector, contextLabel);

            if isempty(referenceSubjectOrder)
                referenceSubjectOrder = makeSubjectOrderReference(subjectID, groupVector, educationVector);
                permutationIndex = generatePermutationIndexMatrix(size(Y,1), cfg.pli.nPerm);
                fprintf('Synchronized permutation matrix generated: n = %d, B = %d\n', size(Y,1), cfg.pli.nPerm);
            else
                assertSameSubjectOrder(referenceSubjectOrder, subjectID, groupVector, educationVector, contextLabel);
            end

            [edgeNodeIdx, nodeNames] = parseEdgeNamesForPLI(edgeNames);
            if numel(nodeNames) ~= cfg.expectedChannels
                error('Microstate:Montage', 'Expected a complete graph over %d channels.', cfg.expectedChannels);
            end
            if isempty(referenceEdgeNames)
                referenceEdgeNames = edgeNames;
                referenceEdgeNodeIdx = edgeNodeIdx;
            else
                assertEdgeStructureForPLI(referenceEdgeNames, referenceEdgeNodeIdx, edgeNames, edgeNodeIdx, contextLabel);
            end

            data = emptyContextData();
            data.ContextIndex = contextIndex;
            data.Band = string(bandName);
            data.StateNumber = s;
            data.StateLabel = string(stateLabel);
            data.SheetName = string(sheetName);
            data.ContextLabel = string(contextLabel);
            data.Y = Y;
            data.Group = groupVector;
            data.Education = educationVector;
            data.SubjectID = subjectID;
            data.EdgeNames = edgeNames;
            data.EdgeNodeIdx = edgeNodeIdx;
            data.NodeNames = nodeNames;
            contextData(contextIndex) = data;

            result = runOmnibusContextNBS(data, cfg, permutationIndex);
            omnibusContextResults(contextIndex) = result;
        end
    end
end

function [Y, groupVector, educationVector, subjectID, edgeNames] = loadPLIContextSorted(cfg, demoInfo, sheetName)
    Y = [];
    groupVector = [];
    educationVector = [];
    subjectID = strings(0,1);
    edgeNames = [];

    for gi = 1:numel(cfg.groupOrder)
        groupLabel = cfg.groupOrder{gi};
        expectedCode = cfg.groupCodes(gi);
        fileName = cfg.pliFiles.(groupLabel);

        T = readTablePreserve(fileName, sheetName);
        idColumn = findColumn(T, {'ID'});
        currentEdgeNames = identifyPLIEdgeColumns(T);
        if isempty(currentEdgeNames)
            error('No PLI edge columns were detected in %s, sheet %s.', fileName, sheetName);
        end
        if isempty(edgeNames)
            edgeNames = currentEdgeNames;
        elseif numel(edgeNames) ~= numel(currentEdgeNames) || any(string(edgeNames(:)) ~= string(currentEdgeNames(:)))
            error('PLI edge columns differ across groups in sheet %s. First mismatch occurs in group %s.', sheetName, groupLabel);
        end

        Yg = tableToDoubleMatrixPLI(T(:, currentEdgeNames));
        pliID = T.(idColumn);
        demographicIndex = matchPLIToDemographicRows(pliID, groupLabel, demoInfo, expectedCode);

        Y = [Y; Yg];
        groupVector = [groupVector; demoInfo.Group(demographicIndex)];
        educationVector = [educationVector; demoInfo.Education(demographicIndex)];
        subjectID = [subjectID; demoInfo.ID(demographicIndex)];
    end

    edgeNames = string(edgeNames(:));

    sortingKey = string(groupVector(:)) + "_" + subjectID(:);
    [~, sortingIndex] = sort(sortingKey);
    Y = Y(sortingIndex, :);
    groupVector = groupVector(sortingIndex);
    educationVector = educationVector(sortingIndex);
    subjectID = subjectID(sortingIndex);
end

function edgeNames = identifyPLIEdgeColumns(T)
    names = string(T.Properties.VariableNames);
    normalizedNames = normalizeColumnNames(names);
    metadataCandidates = normalizeColumnNames(["ID", "FileName", "File Name", "Filename", "Group", "Education"]);
    isMetadata = ismember(normalizedNames, metadataCandidates);
    edgeNames = cellstr(names(~isMetadata));
end

function M = tableToDoubleMatrixPLI(T)
    A = table2array(T);
    if isnumeric(A)
        M = double(A);
    else
        M = str2double(string(A));
    end
end

function demographicIndex = matchPLIToDemographicRows(pliID, groupLabel, demoInfo, expectedCode)
    pliKey = analysisKeys(pliID);
    eligibleIndex = find(demoInfo.Group == expectedCode);
    [isMatched, localIndex] = ismember(pliKey, demoInfo.ID(eligibleIndex));
    if isempty(eligibleIndex) || numel(pliKey) ~= numel(eligibleIndex) || ~all(isMatched)
        error('Microstate:UnmatchedID', 'Group %s requires one matching PLI row for every demographic row.', groupLabel);
    end
    demographicIndex = eligibleIndex(localIndex(:));
    if any(demoInfo.Group(demographicIndex) ~= expectedCode)
        error('Internal demographic group matching error for group %s.', groupLabel);
    end
end

function validatePLIContextData(Y, groupVector, educationVector, contextLabel)
    if size(Y,1) ~= numel(groupVector) || size(Y,1) ~= numel(educationVector)
        error('Dimension mismatch in PLI context %s.', contextLabel);
    end
    if ~isreal(Y) || any(~isfinite(Y(:)) | Y(:) < 0 | Y(:) > 1)
        error('Expected finite real squared PLI values in [0,1] for context %s.', contextLabel);
    end
    if any(~isfinite(groupVector)) || any(~isfinite(educationVector))
        error('Non-finite Group or Education value detected in context %s.', contextLabel);
    end
    if any(~ismember(groupVector, [0 1 2 3]))
        badCodes = unique(groupVector(~ismember(groupVector, [0 1 2 3])));
        error('Unexpected group code(s) in context %s: %s', contextLabel, mat2str(badCodes(:)'));
    end
    for g = [0 1 2 3]
        if ~any(groupVector == g)
            error('Group code %d has no observations in context %s.', g, contextLabel);
        end
    end
end

function reference = makeSubjectOrderReference(subjectID, groupVector, educationVector)
    reference = table(subjectID(:), groupVector(:), educationVector(:), ...
        'VariableNames', {'SubjectID', 'Group', 'Education'});
end

function assertSameSubjectOrder(reference, subjectID, groupVector, educationVector, contextLabel)
    current = table(subjectID(:), groupVector(:), educationVector(:), ...
        'VariableNames', {'SubjectID', 'Group', 'Education'});
    if height(reference) ~= height(current)
        error('Subject count mismatch in context %s.', contextLabel);
    end
    if any(reference.SubjectID ~= current.SubjectID) || any(reference.Group ~= current.Group) || any(abs(reference.Education - current.Education) > 1e-10)
        error('Subject order mismatch in context %s. Synchronized permutation requires identical subject order across contexts.', contextLabel);
    end
end

% Generates one shared permutation matrix reused synchronously across all band-by-microstate contexts for NPC.
function permutationIndex = generatePermutationIndexMatrix(nSubjects, nPerm)
    permutationIndex = zeros(nSubjects, nPerm);
    for p = 1:nPerm
        permutationIndex(:,p) = randperm(nSubjects)';
    end
end

function [edgeNodeIdx, nodeNames] = parseEdgeNamesForPLI(edgeNames)
    edgeNames = string(edgeNames(:));
    nEdges = numel(edgeNames);
    nodeA = strings(nEdges,1);
    nodeB = strings(nEdges,1);

    for i = 1:nEdges
        parts = split(edgeNames(i), '-');
        if numel(parts) ~= 2
            error('PLI edge name "%s" cannot be parsed. Expected format is Node1-Node2.', edgeNames(i));
        end
        nodeA(i) = strtrim(parts(1));
        nodeB(i) = strtrim(parts(2));
    end

    nodeNames = unique([nodeA; nodeB], 'stable');
    [tfA, idxA] = ismember(nodeA, nodeNames);
    [tfB, idxB] = ismember(nodeB, nodeNames);
    if any(~tfA) || any(~tfB)
        error('Failed to map PLI edge endpoints to node indices.');
    end
    edgeNodeIdx = [idxA(:), idxB(:)];

    nNodes = numel(nodeNames);
    if any(strlength(nodeNames)==0) || numel(unique(lower(nodeNames))) ~= nNodes || ...
            any(idxA == idxB) || nNodes*(nNodes-1)/2 ~= nEdges || ...
            size(unique(sort(edgeNodeIdx,2), 'rows'), 1) ~= nEdges
        error('Microstate:Edges', 'Require each distinct unordered channel pair exactly once.');
    end
end

function assertEdgeStructureForPLI(referenceEdgeNames, referenceEdgeNodeIdx, edgeNames, edgeNodeIdx, contextLabel)
    if numel(referenceEdgeNames) ~= numel(edgeNames) || any(string(referenceEdgeNames(:)) ~= string(edgeNames(:)))
        error('PLI edge name/order mismatch detected in context %s.', contextLabel);
    end
    if any(referenceEdgeNodeIdx(:) ~= edgeNodeIdx(:))
        error('PLI edge node-index structure mismatch detected in context %s.', contextLabel);
    end
end

function result = runOmnibusContextNBS(contextData, cfg, permutationIndex)
    Y = contextData.Y;
    groupVector = contextData.Group;
    educationVector = contextData.Education;
    edgeNodeIdx = contextData.EdgeNodeIdx;
    edgeNames = contextData.EdgeNames;
    nodeNames = contextData.NodeNames;
    contextLabel = contextData.ContextLabel;

    X = buildFullDesign(groupVector, educationVector);
    Z = [ones(size(Y,1),1), zscoreSafe(educationVector)];
    C = [0 1 0 0 0; 0 0 1 0 0; 0 0 0 1 0];

    model = prepareGLM(X, C);
    [Fobs, pUncorrected, df1, df2, partialEtaSquared, mse, Bfull] = computeOmnibusF(Y, model);
    adjustedMeans = computeAdjustedGroupMeans(Bfull);
    criticalF = finv(1 - cfg.pli.componentFormingP, df1, df2);

    observedComponents = computeNBSComponentsForPLI(Fobs(:), Fobs(:) > criticalF, edgeNodeIdx, edgeNames, nodeNames, cfg.pli.componentMetric);
    observedMaxMetric = getMaxComponentMetricFromComponents(observedComponents);

    Bz = Z \ Y;
    fittedReduced = Z * Bz;
    flat = max(Y,[],1) == min(Y,[],1);
    fittedReduced(:,flat) = Y(:,flat);
    residualReduced = Y - fittedReduced;

    nPerm = size(permutationIndex, 2);
    maxComponentNull = zeros(nPerm, 1);
    maxEdgeStatNull = zeros(nPerm, 1);

    if cfg.pli.verbose
        fprintf('%s | Omnibus GLM: df1 = %d, df2 = %d, Fcrit = %.6f\n', contextLabel, df1, df2, criticalF);
        fprintf('%s | Observed suprathreshold components: %d\n', contextLabel, numel(observedComponents));
    end

    for p = 1:nPerm
        idx = permutationIndex(:,p);
        Yperm = fittedReduced + residualReduced(idx, :);
        Fperm = computeOmnibusF(Yperm, model);
        Fperm = Fperm(:);
        maxComponentNull(p) = maxComponentMetricForPLI(Fperm, Fperm > criticalF, edgeNodeIdx, cfg.pli.componentMetric);
        maxEdgeStatNull(p) = max(Fperm);

        if cfg.pli.verbose && (mod(p, 1000) == 0 || p == nPerm)
            fprintf('%s | Omnibus permutations: %d / %d\n', contextLabel, p, nPerm);
        end
    end

    contextP = empiricalUpperTailPObserved(observedMaxMetric, maxComponentNull);

    for c = 1:numel(observedComponents)
        edgeIdx = observedComponents(c).EdgeIdx;
        observedComponents(c).PNBS_WithinContext = empiricalUpperTailPObserved(observedComponents(c).MetricValue, maxComponentNull);
        observedComponents(c).MeanF = mean(Fobs(edgeIdx));
        observedComponents(c).MeanPartialEtaSquared = mean(partialEtaSquared(edgeIdx));
        observedComponents(c).MeanMSE = mean(mse(edgeIdx));
    end

    result = emptyOmnibusContextResult();
    result.ContextIndex = contextData.ContextIndex;
    result.Band = contextData.Band;
    result.StateNumber = contextData.StateNumber;
    result.StateLabel = contextData.StateLabel;
    result.SheetName = contextData.SheetName;
    result.ContextLabel = contextData.ContextLabel;
    result.NSubjects = size(Y,1);
    result.NEdges = size(Y,2);
    result.NNodes = numel(nodeNames);
    result.DF1 = df1;
    result.DF2 = df2;
    result.ComponentFormingP = cfg.pli.componentFormingP;
    result.ComponentFormingThreshold = criticalF;
    result.NPerm = nPerm;
    result.NComponents = numel(observedComponents);
    result.ObservedMaxComponentMetric = observedMaxMetric;
    result.ContextNBSP = contextP;
    result.StateMaxT_FWER_P_withinBand = NaN;
    result.StateSignificant_withinBand = false;
    result.Components = observedComponents;
    result.MaxComponentNull = maxComponentNull;
    result.MaxEdgeStatNull = maxEdgeStatNull;
    result.EdgeStats = struct('F', Fobs(:), 'PUncorrected', pUncorrected(:), 'PartialEtaSquared', partialEtaSquared(:), ...
                              'MSE', mse(:), 'AdjustedMeans', adjustedMeans);
    result.EdgeNames = edgeNames;
    result.NodeNames = nodeNames;
    result.EdgeNodeIdx = edgeNodeIdx;
end

% Fisher nonparametric combination across microstate-level NBS p-values with max-T FWER across frequency bands.
function bandResults = computeOmnibusBandNPC(contextResults, cfg)
    if lower(string(cfg.pli.combinationMethod)) ~= "fisher"
        error('Unsupported PLI combination method: %s. Currently implemented method is fisher.', cfg.pli.combinationMethod);
    end

    nPerm = contextResults(1).NPerm;
    nBands = numel(cfg.pli.bands);
    bandPermutationStatistic = nan(nPerm, nBands);
    bandResults = repmat(emptyBandOmnibusResult(), nBands, 1);

    for b = 1:nBands
        bandName = string(cfg.pli.bands{b});
        idx = find([contextResults.Band] == bandName);
        if isempty(idx)
            error('No PLI contexts were found for band %s.', bandName);
        end
        [~, order] = sort([contextResults(idx).StateNumber]);
        idx = idx(order);

        observedP = nan(numel(idx), 1);
        nullP = nan(nPerm, numel(idx));
        for j = 1:numel(idx)
            % Rank the combined (B + 1) exchangeable pool identically for observed and null statistics (Winkler et al., 2016).
            poolValues = [contextResults(idx(j)).ObservedMaxComponentMetric; contextResults(idx(j)).MaxComponentNull(:)];
            poolP = empiricalUpperTailPExchangeablePool(poolValues);
            observedP(j) = poolP(1);
            nullP(:,j) = poolP(2:end);
        end

        [observedStatistic, nullStatistic, fisherApproxP] = fisherCombinationStatistic(observedP, nullP);
        bandPermutationStatistic(:,b) = nullStatistic;

        result = emptyBandOmnibusResult();
        result.Band = bandName;
        result.NContexts = numel(idx);
        result.ContextIndices = idx(:)';
        result.ContextLabels = strjoin([contextResults(idx).ContextLabel], ';');
        result.ContextP = observedP(:)';
        result.FisherStatistic = observedStatistic;
        result.FisherChiSquareP_DescriptiveOnly = fisherApproxP;
        result.NPCPermutationP_Uncorrected = empiricalUpperTailPObserved(observedStatistic, nullStatistic);
        result.MaxT_FWER_P_acrossBands = NaN;
        result.Significant_MaxT_FWER = false;
        result.NPerm = nPerm;
        result.MinContextP = min(observedP);
        result.NumContexts_P_lt_0p05 = sum(observedP < 0.05);
        result.NumContexts_P_lt_0p10 = sum(observedP < 0.10);
        bandResults(b) = result;
    end

    maxBandNull = max(bandPermutationStatistic, [], 2);
    for b = 1:nBands
        bandResults(b).MaxT_FWER_P_acrossBands = empiricalUpperTailPObserved(bandResults(b).FisherStatistic, maxBandNull);
        bandResults(b).Significant_MaxT_FWER = bandResults(b).MaxT_FWER_P_acrossBands < cfg.alphaFWER;
    end

    fprintf('\nPLI band-level omnibus NPC/NBS result:\n');
    for b = 1:nBands
        fprintf('  %s: Fisher = %.6f, NPC p = %.6f, max-T FWER p = %.6f\n', ...
            char(bandResults(b).Band), bandResults(b).FisherStatistic, ...
            bandResults(b).NPCPermutationP_Uncorrected, bandResults(b).MaxT_FWER_P_acrossBands);
    end
end

function contextResults = assignOmnibusLocalizationPValues(contextResults, bandResults, cfg)
    for b = 1:numel(bandResults)
        if ~bandResults(b).Significant_MaxT_FWER
            continue;
        end
        idx = bandResults(b).ContextIndices;
        stateMaxComponentNull = zeros(contextResults(idx(1)).NPerm, numel(idx));
        stateMaxEdgeNull = zeros(contextResults(idx(1)).NPerm, numel(idx));
        for j = 1:numel(idx)
            stateMaxComponentNull(:,j) = contextResults(idx(j)).MaxComponentNull;
            stateMaxEdgeNull(:,j) = contextResults(idx(j)).MaxEdgeStatNull;
        end
        maxComponentAcrossStates = max(stateMaxComponentNull, [], 2);
        maxEdgeAcrossStates = max(stateMaxEdgeNull, [], 2);

        for j = 1:numel(idx)
            cidx = idx(j);
            contextResults(cidx).StateMaxT_FWER_P_withinBand = empiricalUpperTailPObserved(contextResults(cidx).ObservedMaxComponentMetric, maxComponentAcrossStates);
            contextResults(cidx).StateSignificant_withinBand = contextResults(cidx).StateMaxT_FWER_P_withinBand < cfg.alphaFWER;
            contextResults(cidx).BandLevelSignificant = true;
            contextResults(cidx).BandLevelMaxT_FWER_P = bandResults(b).MaxT_FWER_P_acrossBands;
            contextResults(cidx).BandLevelNPCPermutationP = bandResults(b).NPCPermutationP_Uncorrected;
            contextResults(cidx).MaxComponentNull_withinBandStates = maxComponentAcrossStates;
            contextResults(cidx).MaxEdgeStatNull_withinBandStates = maxEdgeAcrossStates;
            for k = 1:numel(contextResults(cidx).Components)
                contextResults(cidx).Components(k).PMaxT_withinBandStates = empiricalUpperTailPObserved(contextResults(cidx).Components(k).MetricValue, maxComponentAcrossStates);
                contextResults(cidx).Components(k).Significant_withinBandStates = contextResults(cidx).Components(k).PMaxT_withinBandStates < cfg.alphaFWER;
            end
        end
    end
end

function [componentMasks, edgeMasks] = collectOmnibusDefinedPosthocMasks(contextResults, bandResults, cfg)
    componentMasks = emptyPosthocMask();
    componentMasks = componentMasks([]);
    edgeMasks = emptyPosthocMask();
    edgeMasks = edgeMasks([]);

    componentCounter = 0;
    edgeCounter = 0;

    for b = 1:numel(bandResults)
        if ~bandResults(b).Significant_MaxT_FWER
            continue;
        end
        contextIndices = bandResults(b).ContextIndices;
        for j = 1:numel(contextIndices)
            ctx = contextResults(contextIndices(j));
            for c = 1:numel(ctx.Components)
                comp = ctx.Components(c);
                if ~comp.Significant_withinBandStates
                    continue;
                end

                componentCounter = componentCounter + 1;
                componentMasks(componentCounter,1) = makePosthocMaskFromComponent(ctx, comp, componentCounter);

                if isempty(ctx.MaxEdgeStatNull_withinBandStates)
                    continue;
                end
                for e = comp.EdgeIdx
                    edgeFWERP = empiricalUpperTailPObserved(ctx.EdgeStats.F(e), ctx.MaxEdgeStatNull_withinBandStates);
                    if edgeFWERP < cfg.alphaFWER
                        edgeCounter = edgeCounter + 1;
                        edgeMasks(edgeCounter,1) = makePosthocMaskFromEdge(ctx, comp, e, edgeFWERP, edgeCounter);
                    end
                end
            end
        end
    end
end

function mask = makePosthocMaskFromComponent(ctx, comp, maskID)
    mask = emptyPosthocMask();
    mask.MaskID = maskID;
    mask.MaskType = "Component";
    mask.MaskLabel = sprintf('%s_component_%d', char(ctx.ContextLabel), comp.ComponentID);
    mask.Band = ctx.Band;
    mask.ContextIndex = ctx.ContextIndex;
    mask.ContextLabel = ctx.ContextLabel;
    mask.StateLabel = ctx.StateLabel;
    mask.ComponentID = comp.ComponentID;
    mask.EdgeIdx = comp.EdgeIdx(:)';
    mask.NEdges = comp.Extent;
    mask.NNodes = numel(comp.NodeIdx);
    mask.NodeList = comp.NodeList;
    mask.EdgeList = comp.EdgeList;
    mask.EdgeName = "";
    mask.OmnibusComponent_NBSP_WithinContext = comp.PNBS_WithinContext;
    mask.OmnibusComponent_MaxT_FWER_P_withinBandStates = comp.PMaxT_withinBandStates;
    mask.OmnibusEdge_F = NaN;
    mask.OmnibusEdge_UncorrectedP = NaN;
    mask.OmnibusEdge_MaxT_FWER_P_withinBandStates = NaN;
    mask.OmnibusEdge_PartialEtaSquared = NaN;
    mask.Band_MaxT_FWER_P_acrossBands = ctx.BandLevelMaxT_FWER_P;
    mask.State_MaxT_FWER_P_withinBand = ctx.StateMaxT_FWER_P_withinBand;
end

function mask = makePosthocMaskFromEdge(ctx, comp, edgeIndex, edgeFWERP, maskID)
    mask = emptyPosthocMask();
    mask.MaskID = maskID;
    mask.MaskType = "Edge";
    mask.MaskLabel = sprintf('%s_edge_%s', char(ctx.ContextLabel), char(string(ctx.EdgeNames(edgeIndex))));
    mask.Band = ctx.Band;
    mask.ContextIndex = ctx.ContextIndex;
    mask.ContextLabel = ctx.ContextLabel;
    mask.StateLabel = ctx.StateLabel;
    mask.ComponentID = comp.ComponentID;
    mask.EdgeIdx = edgeIndex;
    mask.NEdges = 1;
    nodes = ctx.EdgeNodeIdx(edgeIndex, :);
    mask.NNodes = numel(unique(nodes));
    mask.NodeList = strjoin(ctx.NodeNames(unique(nodes)), ';');
    mask.EdgeList = string(ctx.EdgeNames(edgeIndex));
    mask.EdgeName = string(ctx.EdgeNames(edgeIndex));
    mask.OmnibusComponent_NBSP_WithinContext = comp.PNBS_WithinContext;
    mask.OmnibusComponent_MaxT_FWER_P_withinBandStates = comp.PMaxT_withinBandStates;
    mask.OmnibusEdge_F = ctx.EdgeStats.F(edgeIndex);
    mask.OmnibusEdge_UncorrectedP = ctx.EdgeStats.PUncorrected(edgeIndex);
    mask.OmnibusEdge_MaxT_FWER_P_withinBandStates = edgeFWERP;
    mask.OmnibusEdge_PartialEtaSquared = ctx.EdgeStats.PartialEtaSquared(edgeIndex);
    mask.Band_MaxT_FWER_P_acrossBands = ctx.BandLevelMaxT_FWER_P;
    mask.State_MaxT_FWER_P_withinBand = ctx.StateMaxT_FWER_P_withinBand;
end

function results = runMaskPairwisePosthoc(masks, contextData, permutationIndex, cfg, maskFamily)
    contrasts = getPairwiseContrasts();
    nMasks = numel(masks);
    nContrasts = numel(contrasts);
    nTests = nMasks * nContrasts;
    nPerm = size(permutationIndex, 2);

    results = repmat(emptyMaskPosthocResult(), nTests, 1);
    nullAbsT = nan(nPerm, nTests);
    observedAbsT = nan(nTests, 1);

    testIndex = 0;
    for m = 1:nMasks
        mask = masks(m);
        ctx = contextData(mask.ContextIndex);
        if isempty(mask.EdgeIdx)
            error('Empty edge index was encountered in post-hoc mask %s.', mask.MaskLabel);
        end
        y = mean(ctx.Y(:, mask.EdgeIdx), 2);
        X = buildFullDesign(ctx.Group, ctx.Education);
        Bfull = X \ y;
        adjustedMeans = computeAdjustedGroupMeans(Bfull);

        for k = 1:nContrasts
            contrast = contrasts(k);
            testIndex = testIndex + 1;

            [model, Z] = reparameterizeDesignForContrast(X, contrast.Vector(:)');
            [tObs, betaContrast, pParametric, df, mse] = computeTForFirstRegressor(y, model);
            tObs = tObs(1);
            betaContrast = betaContrast(1);
            pParametric = pParametric(1);
            mse = mse(1);
            observedAbsT(testIndex) = abs(tObs);

            Bz = Z \ y;
            fittedNull = Z * Bz;
            residualNull = y - fittedNull;

            for p = 1:nPerm
                idx = permutationIndex(:,p);
                yPerm = fittedNull + residualNull(idx, :);
                tPerm = computeTForFirstRegressor(yPerm, model);
                nullAbsT(p, testIndex) = abs(tPerm(1));
            end

            J = 1 - 3 / (4*df - 1);
            hedgesG = J * betaContrast / sqrt(mse);

            r = emptyMaskPosthocResult();
            r.MaskFamily = string(maskFamily);
            r.CorrectionFamily = sprintf('%s_masks_x_pairwise_contrasts', maskFamily);
            r.MaskID = mask.MaskID;
            r.MaskType = mask.MaskType;
            r.MaskLabel = mask.MaskLabel;
            r.Band = mask.Band;
            r.ContextIndex = mask.ContextIndex;
            r.ContextLabel = mask.ContextLabel;
            r.StateLabel = mask.StateLabel;
            r.ComponentID = mask.ComponentID;
            r.EdgeName = mask.EdgeName;
            r.NEdges = mask.NEdges;
            r.NNodes = mask.NNodes;
            r.NodeList = mask.NodeList;
            r.EdgeList = mask.EdgeList;
            r.ContrastName = string(contrast.Name);
            r.Group1 = string(contrast.Group1);
            r.Group2 = string(contrast.Group2);
            r.NSubjects = numel(y);
            r.DF = df;
            r.T = tObs;
            r.AbsT = abs(tObs);
            r.PParametric = pParametric;
            r.PPermutation_Uncorrected = NaN;
            r.MaxT_FWER_P = NaN;
            r.Significant_MaxT_FWER = false;
            r.AdjustedDifference_Group1MinusGroup2 = betaContrast;
            r.HedgesG = hedgesG;
            r.Direction = string(directionFromBeta(betaContrast, contrast.Group1, contrast.Group2));
            r.AdjustedMean_HC = adjustedMeans(1);
            r.AdjustedMean_MDD = adjustedMeans(2);
            r.AdjustedMean_BD = adjustedMeans(3);
            r.AdjustedMean_SZ = adjustedMeans(4);
            r.MSE = mse;
            r.OmnibusComponent_NBSP_WithinContext = mask.OmnibusComponent_NBSP_WithinContext;
            r.OmnibusComponent_MaxT_FWER_P_withinBandStates = mask.OmnibusComponent_MaxT_FWER_P_withinBandStates;
            r.OmnibusEdge_F = mask.OmnibusEdge_F;
            r.OmnibusEdge_UncorrectedP = mask.OmnibusEdge_UncorrectedP;
            r.OmnibusEdge_MaxT_FWER_P_withinBandStates = mask.OmnibusEdge_MaxT_FWER_P_withinBandStates;
            r.OmnibusEdge_PartialEtaSquared = mask.OmnibusEdge_PartialEtaSquared;
            r.State_MaxT_FWER_P_withinBand = mask.State_MaxT_FWER_P_withinBand;
            r.Band_MaxT_FWER_P_acrossBands = mask.Band_MaxT_FWER_P_acrossBands;
            results(testIndex) = r;

            if cfg.pli.verbose
                fprintf('  %s post-hoc %03d/%03d: %s | %s\n', maskFamily, testIndex, nTests, char(mask.MaskLabel), contrast.Name);
            end
        end
    end

    maxAbsTNull = max(nullAbsT, [], 2);
    for i = 1:nTests
        results(i).PPermutation_Uncorrected = empiricalUpperTailPObserved(observedAbsT(i), nullAbsT(:,i));
        results(i).MaxT_FWER_P = empiricalUpperTailPObserved(observedAbsT(i), maxAbsTNull);
        results(i).Significant_MaxT_FWER = results(i).MaxT_FWER_P < cfg.alphaFWER;
    end
end

function components = computeNBSComponentsForPLI(statVec, supraMask, edgeNodeIdx, edgeNames, nodeNames, metricType)
    supraIdx = find(supraMask(:));
    if isempty(supraIdx)
        components = emptyPLIComponent();
        components = components([]);
        return;
    end

    nNodes = numel(nodeNames);
    adjacency = cell(nNodes, 1);
    for k = 1:numel(supraIdx)
        edgeIndex = supraIdx(k);
        u = edgeNodeIdx(edgeIndex, 1);
        v = edgeNodeIdx(edgeIndex, 2);
        adjacency{u}(end+1) = v;
        adjacency{v}(end+1) = u;
    end

    presentNodes = unique(edgeNodeIdx(supraIdx, :));
    visited = false(nNodes, 1);
    components = emptyPLIComponent();
    components = components([]);

    for i = 1:numel(presentNodes)
        seed = presentNodes(i);
        if visited(seed)
            continue;
        end
        queue = seed;
        visited(seed) = true;
        componentNodes = [];
        while ~isempty(queue)
            u = queue(1);
            queue(1) = [];
            componentNodes(end+1) = u;
            neighbors = adjacency{u};
            for j = 1:numel(neighbors)
                v = neighbors(j);
                if ~visited(v)
                    visited(v) = true;
                    queue(end+1) = v;
                end
            end
        end
        inComponent = ismember(edgeNodeIdx(supraIdx,1), componentNodes) & ismember(edgeNodeIdx(supraIdx,2), componentNodes);
        componentEdges = supraIdx(inComponent);
        extent = numel(componentEdges);
        intensity = sum(statVec(componentEdges));
        if strcmpi(metricType, 'extent')
            metricValue = extent;
        elseif strcmpi(metricType, 'intensity')
            metricValue = intensity;
        else
            error('Unknown NBS component metric: %s. Use extent or intensity.', metricType);
        end
        component = emptyPLIComponent();
        component.EdgeIdx = componentEdges(:)';
        component.NodeIdx = componentNodes(:)';
        component.Extent = extent;
        component.Intensity = intensity;
        component.MetricValue = metricValue;
        component.NodeList = strjoin(nodeNames(componentNodes), ';');
        component.EdgeList = strjoin(edgeNames(componentEdges), ';');
        components(end+1,1) = component;
    end

    if ~isempty(components)
        [~, order] = sort([components.MetricValue], 'descend');
        components = components(order);
        for c = 1:numel(components)
            components(c).ComponentID = c;
        end
    end
end

function maxMetric = maxComponentMetricForPLI(statVec, supraMask, edgeNodeIdx, metricType)
    supraIdx = find(supraMask(:));
    if isempty(supraIdx)
        maxMetric = 0;
        return;
    end

    nNodes = max(edgeNodeIdx(:));
    adjacency = cell(nNodes, 1);
    for k = 1:numel(supraIdx)
        edgeIndex = supraIdx(k);
        u = edgeNodeIdx(edgeIndex, 1);
        v = edgeNodeIdx(edgeIndex, 2);
        adjacency{u}(end+1) = v;
        adjacency{v}(end+1) = u;
    end

    presentNodes = unique(edgeNodeIdx(supraIdx, :));
    visited = false(nNodes, 1);
    maxMetric = 0;
    for i = 1:numel(presentNodes)
        seed = presentNodes(i);
        if visited(seed)
            continue;
        end
        queue = seed;
        visited(seed) = true;
        componentNodes = [];
        while ~isempty(queue)
            u = queue(1);
            queue(1) = [];
            componentNodes(end+1) = u;
            neighbors = adjacency{u};
            for j = 1:numel(neighbors)
                v = neighbors(j);
                if ~visited(v)
                    visited(v) = true;
                    queue(end+1) = v;
                end
            end
        end
        inComponent = ismember(edgeNodeIdx(supraIdx,1), componentNodes) & ismember(edgeNodeIdx(supraIdx,2), componentNodes);
        componentEdges = supraIdx(inComponent);
        if strcmpi(metricType, 'extent')
            value = numel(componentEdges);
        elseif strcmpi(metricType, 'intensity')
            value = sum(statVec(componentEdges));
        else
            error('Unknown NBS component metric: %s.', metricType);
        end
        if value > maxMetric
            maxMetric = value;
        end
    end
end

function metric = getMaxComponentMetricFromComponents(components)
    if isempty(components)
        metric = 0;
    else
        metric = max([components.MetricValue]);
    end
end

function p = empiricalUpperTailPObserved(observedValue, nullValues)
    nullValues = nullValues(:);
    p = (1 + sum(nullValues >= observedValue)) / (numel(nullValues) + 1);
    p = min(max(p, 1 / (numel(nullValues) + 1)), 1);
end

function p = empiricalUpperTailPExchangeablePool(poolValues)
    poolValues = poolValues(:);
    nTotal = numel(poolValues);
    [sortedValues, sortIndex] = sort(poolValues, 'ascend');
    countGreaterEqual = zeros(nTotal, 1);
    i = 1;
    while i <= nTotal
        j = i;
        while j < nTotal && sortedValues(j+1) == sortedValues(i)
            j = j + 1;
        end
        countGreaterEqual(i:j) = nTotal - i + 1;
        i = j + 1;
    end
    pSorted = countGreaterEqual ./ nTotal;
    p = nan(nTotal, 1);
    p(sortIndex) = pSorted;
    p = min(max(p, 1 / nTotal), 1);
end

function [observedStatistic, nullStatistic, fisherApproxP] = fisherCombinationStatistic(observedP, nullP)
    observedP = observedP(:);
    nullP = double(nullP);
    nPerm = size(nullP, 1);
    pFloor = 1 / (nPerm + 1);
    observedP = min(max(double(observedP), pFloor), 1);
    nullP = min(max(nullP, pFloor), 1);
    observedStatistic = -2 * sum(log(observedP));
    nullStatistic = -2 * sum(log(nullP), 2);
    fisherApproxP = 1 - chi2cdfSafe(observedStatistic, 2 * numel(observedP));
end

function p = chi2cdfSafe(x, df)
    if exist('chi2cdf', 'file') == 2
        p = chi2cdf(x, df);
    else
        p = gammainc(x / 2, df / 2, 'lower');
    end
end

function T = makePLIBandOmnibusTable(bandResults)
    n = numel(bandResults);
    T = table();
    T.Band = strings(n,1);
    T.NContexts = nan(n,1);
    T.FisherStatistic = nan(n,1);
    T.FisherChiSquareP_DescriptiveOnly = nan(n,1);
    T.NPCPermutationP_Uncorrected = nan(n,1);
    T.MaxT_FWER_P_acrossBands = nan(n,1);
    T.Significant_MaxT_FWER = false(n,1);
    T.MinContextNBSP = nan(n,1);
    T.NumContexts_ContextP_lt_0p05 = nan(n,1);
    T.ContextP_MS_A = nan(n,1);
    T.ContextP_MS_B = nan(n,1);
    T.ContextP_MS_C = nan(n,1);
    T.ContextP_MS_D = nan(n,1);
    T.ContextP_MS_E = nan(n,1);
    T.InferenceInterpretation = strings(n,1);
    for i = 1:n
        T.Band(i) = bandResults(i).Band;
        T.NContexts(i) = bandResults(i).NContexts;
        T.FisherStatistic(i) = bandResults(i).FisherStatistic;
        T.FisherChiSquareP_DescriptiveOnly(i) = bandResults(i).FisherChiSquareP_DescriptiveOnly;
        T.NPCPermutationP_Uncorrected(i) = bandResults(i).NPCPermutationP_Uncorrected;
        T.MaxT_FWER_P_acrossBands(i) = bandResults(i).MaxT_FWER_P_acrossBands;
        T.Significant_MaxT_FWER(i) = bandResults(i).Significant_MaxT_FWER;
        T.MinContextNBSP(i) = bandResults(i).MinContextP;
        T.NumContexts_ContextP_lt_0p05(i) = bandResults(i).NumContexts_P_lt_0p05;
        cp = bandResults(i).ContextP;
        if numel(cp) >= 5
            T.ContextP_MS_A(i) = cp(1); T.ContextP_MS_B(i) = cp(2); T.ContextP_MS_C(i) = cp(3); T.ContextP_MS_D(i) = cp(4); T.ContextP_MS_E(i) = cp(5);
        end
        if bandResults(i).Significant_MaxT_FWER
            T.InferenceInterpretation(i) = sprintf('%s band-level omnibus network effect is significant after max-T FWER correction across bands.', char(bandResults(i).Band));
        else
            T.InferenceInterpretation(i) = sprintf('%s band-level omnibus network effect is not significant after max-T FWER correction across bands.', char(bandResults(i).Band));
        end
    end
end

function T = makePLIStateOmnibusTable(contextResults, bandResults)
    rows = {};
    for b = 1:numel(bandResults)
        if ~bandResults(b).Significant_MaxT_FWER
            continue;
        end
        idx = bandResults(b).ContextIndices;
        for j = 1:numel(idx)
            ctx = contextResults(idx(j));
            [extent, nNodes, intensity, metric, pComponent, meanF, meanEta] = dominantOmnibusComponentSummary(ctx);
            rows(end+1,:) = {ctx.Band, ctx.ContextLabel, ctx.StateLabel, ctx.NSubjects, ctx.NEdges, ctx.NNodes, ...
                ctx.ContextNBSP, ctx.StateMaxT_FWER_P_withinBand, ctx.StateSignificant_withinBand, ...
                extent, nNodes, intensity, metric, pComponent, meanF, meanEta, ...
                ctx.BandLevelNPCPermutationP, ctx.BandLevelMaxT_FWER_P};
        end
    end
    if isempty(rows)
        T = table();
    else
        T = cell2table(rows, 'VariableNames', {'Band','ContextLabel','StateLabel','NSubjects','NEdges','NNodes', ...
            'ContextNBSP_WithinContext','StateMaxT_FWER_P_withinBand','StateSignificant_withinBand', ...
            'DominantComponent_Extent_NEdges','DominantComponent_NNodes','DominantComponent_Intensity','DominantComponent_MetricValue', ...
            'DominantComponent_NBSP_WithinContext','DominantComponent_MeanF','DominantComponent_MeanPartialEtaSquared', ...
            'Band_NPCPermutationP_Uncorrected','Band_MaxT_FWER_P_acrossBands'});
    end
end

function T = makePLIComponentOmnibusTable(contextResults, bandResults, cfg)
    rows = {};
    for b = 1:numel(bandResults)
        if ~bandResults(b).Significant_MaxT_FWER
            continue;
        end
        idx = bandResults(b).ContextIndices;
        for j = 1:numel(idx)
            ctx = contextResults(idx(j));
            for c = 1:numel(ctx.Components)
                comp = ctx.Components(c);
                if strcmpi(cfg.pli.componentLocalizationOutput, 'significant_only') && ~comp.Significant_withinBandStates
                    continue;
                end
                rows(end+1,:) = {ctx.Band, ctx.ContextLabel, ctx.StateLabel, comp.ComponentID, comp.Extent, numel(comp.NodeIdx), ...
                    comp.Intensity, comp.MetricValue, comp.PNBS_WithinContext, comp.PMaxT_withinBandStates, comp.Significant_withinBandStates, ...
                    comp.MeanF, comp.MeanPartialEtaSquared, comp.NodeList, comp.EdgeList, ...
                    ctx.StateMaxT_FWER_P_withinBand, ctx.BandLevelMaxT_FWER_P};
            end
        end
    end
    if isempty(rows)
        T = table();
    else
        T = cell2table(rows, 'VariableNames', {'Band','ContextLabel','StateLabel','ComponentID','Extent_NEdges','NNodes', ...
            'Intensity_SumF','MetricValue','NBSP_WithinContext','ComponentMaxT_FWER_P_withinBandStates','ComponentSignificant_withinBandStates', ...
            'MeanF','MeanPartialEtaSquared','NodeList','EdgeList','StateMaxT_FWER_P_withinBand','Band_MaxT_FWER_P_acrossBands'});
    end
end

function T = makePLIEdgeOmnibusTable(contextResults, bandResults, cfg)
    rows = {};
    for b = 1:numel(bandResults)
        if ~bandResults(b).Significant_MaxT_FWER
            continue;
        end
        idx = bandResults(b).ContextIndices;
        for j = 1:numel(idx)
            ctx = contextResults(idx(j));
            if isempty(ctx.MaxEdgeStatNull_withinBandStates)
                continue;
            end
            for c = 1:numel(ctx.Components)
                comp = ctx.Components(c);
                if ~comp.Significant_withinBandStates
                    continue;
                end
                for e = comp.EdgeIdx
                    edgeFWERP = empiricalUpperTailPObserved(ctx.EdgeStats.F(e), ctx.MaxEdgeStatNull_withinBandStates);
                    edgeSig = edgeFWERP < cfg.alphaFWER;
                    if strcmpi(cfg.pli.edgeLocalizationOutput, 'significant_only') && ~edgeSig
                        continue;
                    end
                    means = ctx.EdgeStats.AdjustedMeans(:,e);
                    rows(end+1,:) = {ctx.Band, ctx.ContextLabel, ctx.StateLabel, comp.ComponentID, string(ctx.EdgeNames(e)), ...
                        ctx.EdgeStats.F(e), ctx.EdgeStats.PUncorrected(e), edgeFWERP, edgeSig, ctx.EdgeStats.PartialEtaSquared(e), ...
                        means(1), means(2), means(3), means(4), comp.PMaxT_withinBandStates, ctx.BandLevelMaxT_FWER_P};
                end
            end
        end
    end
    if isempty(rows)
        T = table();
    else
        T = cell2table(rows, 'VariableNames', {'Band','ContextLabel','StateLabel','ComponentID','EdgeName', ...
            'F','EdgeUncorrectedP','EdgeMaxT_FWER_P_withinBandStates','EdgeLevelSignificant_withinBandStates','PartialEtaSquared', ...
            'AdjustedMean_HC','AdjustedMean_MDD','AdjustedMean_BD','AdjustedMean_SZ','ComponentMaxT_FWER_P_withinBandStates','Band_MaxT_FWER_P_acrossBands'});
    end
end

function T = makePLIComponentMaskPosthocTable(results)
    T = makePLIMaskPosthocTable(results);
end

function T = makePLIEdgeMaskPosthocTable(results)
    T = makePLIMaskPosthocTable(results);
end

function T = makePLIMaskPosthocTable(results)
    if isempty(results)
        T = table();
        return;
    end
    n = numel(results);
    T = table();
    T.MaskFamily = strings(n,1);
    T.CorrectionFamily = strings(n,1);
    T.MaskID = nan(n,1);
    T.MaskType = strings(n,1);
    T.MaskLabel = strings(n,1);
    T.Band = strings(n,1);
    T.ContextIndex = nan(n,1);
    T.ContextLabel = strings(n,1);
    T.StateLabel = strings(n,1);
    T.ComponentID = nan(n,1);
    T.EdgeName = strings(n,1);
    T.Mask_NEdges = nan(n,1);
    T.Mask_NNodes = nan(n,1);
    T.ContrastName = strings(n,1);
    T.Group1 = strings(n,1);
    T.Group2 = strings(n,1);
    T.NSubjects = nan(n,1);
    T.DF = nan(n,1);
    T.T = nan(n,1);
    T.AbsT = nan(n,1);
    T.PParametric = nan(n,1);
    T.PPermutation_Uncorrected = nan(n,1);
    T.MaxT_FWER_P_acrossMaskPosthocTests = nan(n,1);
    T.Significant_MaxT_FWER = false(n,1);
    T.AdjustedDifference_Group1MinusGroup2 = nan(n,1);
    T.HedgesG = nan(n,1);
    T.Direction = strings(n,1);
    T.AdjustedMean_HC = nan(n,1);
    T.AdjustedMean_MDD = nan(n,1);
    T.AdjustedMean_BD = nan(n,1);
    T.AdjustedMean_SZ = nan(n,1);
    T.OmnibusComponent_NBSP_WithinContext = nan(n,1);
    T.OmnibusComponent_MaxT_FWER_P_withinBandStates = nan(n,1);
    T.OmnibusEdge_F = nan(n,1);
    T.OmnibusEdge_UncorrectedP = nan(n,1);
    T.OmnibusEdge_MaxT_FWER_P_withinBandStates = nan(n,1);
    T.OmnibusEdge_PartialEtaSquared = nan(n,1);
    T.State_MaxT_FWER_P_withinBand = nan(n,1);
    T.Band_MaxT_FWER_P_acrossBands = nan(n,1);
    T.NodeList = strings(n,1);
    T.EdgeList = strings(n,1);

    for i = 1:n
        T.MaskFamily(i) = results(i).MaskFamily;
        T.CorrectionFamily(i) = results(i).CorrectionFamily;
        T.MaskID(i) = results(i).MaskID;
        T.MaskType(i) = results(i).MaskType;
        T.MaskLabel(i) = results(i).MaskLabel;
        T.Band(i) = results(i).Band;
        T.ContextIndex(i) = results(i).ContextIndex;
        T.ContextLabel(i) = results(i).ContextLabel;
        T.StateLabel(i) = results(i).StateLabel;
        T.ComponentID(i) = results(i).ComponentID;
        T.EdgeName(i) = results(i).EdgeName;
        T.Mask_NEdges(i) = results(i).NEdges;
        T.Mask_NNodes(i) = results(i).NNodes;
        T.ContrastName(i) = results(i).ContrastName;
        T.Group1(i) = results(i).Group1;
        T.Group2(i) = results(i).Group2;
        T.NSubjects(i) = results(i).NSubjects;
        T.DF(i) = results(i).DF;
        T.T(i) = results(i).T;
        T.AbsT(i) = results(i).AbsT;
        T.PParametric(i) = results(i).PParametric;
        T.PPermutation_Uncorrected(i) = results(i).PPermutation_Uncorrected;
        T.MaxT_FWER_P_acrossMaskPosthocTests(i) = results(i).MaxT_FWER_P;
        T.Significant_MaxT_FWER(i) = results(i).Significant_MaxT_FWER;
        T.AdjustedDifference_Group1MinusGroup2(i) = results(i).AdjustedDifference_Group1MinusGroup2;
        T.HedgesG(i) = results(i).HedgesG;
        T.Direction(i) = results(i).Direction;
        T.AdjustedMean_HC(i) = results(i).AdjustedMean_HC;
        T.AdjustedMean_MDD(i) = results(i).AdjustedMean_MDD;
        T.AdjustedMean_BD(i) = results(i).AdjustedMean_BD;
        T.AdjustedMean_SZ(i) = results(i).AdjustedMean_SZ;
        T.OmnibusComponent_NBSP_WithinContext(i) = results(i).OmnibusComponent_NBSP_WithinContext;
        T.OmnibusComponent_MaxT_FWER_P_withinBandStates(i) = results(i).OmnibusComponent_MaxT_FWER_P_withinBandStates;
        T.OmnibusEdge_F(i) = results(i).OmnibusEdge_F;
        T.OmnibusEdge_UncorrectedP(i) = results(i).OmnibusEdge_UncorrectedP;
        T.OmnibusEdge_MaxT_FWER_P_withinBandStates(i) = results(i).OmnibusEdge_MaxT_FWER_P_withinBandStates;
        T.OmnibusEdge_PartialEtaSquared(i) = results(i).OmnibusEdge_PartialEtaSquared;
        T.State_MaxT_FWER_P_withinBand(i) = results(i).State_MaxT_FWER_P_withinBand;
        T.Band_MaxT_FWER_P_acrossBands(i) = results(i).Band_MaxT_FWER_P_acrossBands;
        T.NodeList(i) = results(i).NodeList;
        T.EdgeList(i) = results(i).EdgeList;
    end

end

function [extent, nNodes, intensity, metric, pComponent, meanF, meanEta] = dominantOmnibusComponentSummary(ctx)
    if isempty(ctx.Components)
        extent = 0; nNodes = 0; intensity = 0; metric = 0; pComponent = 1; meanF = NaN; meanEta = NaN;
    else
        comp = ctx.Components(1);
        extent = comp.Extent; nNodes = numel(comp.NodeIdx); intensity = comp.Intensity; metric = comp.MetricValue;
        pComponent = comp.PNBS_WithinContext; meanF = comp.MeanF; meanEta = comp.MeanPartialEtaSquared;
    end
end

function T = makeAnalysisDecisionTable()
    rows = { ...
        'Microstate parameter omnibus', 'FDR-corrected 15-variable Education-adjusted permutation ANCOVA', 'Use BHFDR_Q_across15 and FDRSignificant'; ...
        'Microstate parameter post-hoc', 'Omnibus-FDR-gated pairwise permutation GLM', 'Use BHFDR_Q_acrossPerformedPairwiseTests and FDRSignificant'; ...
        'PLI omnibus primary inference', 'Band-level Fisher-type NPC of five state-context NBS p-values', 'Use MaxT_FWER_P_acrossBands in PLIBandOmnibus'; ...
        'PLI omnibus state localization', 'Performed only within significant bands', 'Use StateMaxT_FWER_P_withinBand in PLIStateLocalization'; ...
        'PLI omnibus component localization', 'NBS components within significant bands', 'Use ComponentMaxT_FWER_P_withinBandStates in PLIComponentLocalization'; ...
        'PLI omnibus edge localization', 'Edge-wise max-T localization within significant omnibus component families', 'Use EdgeMaxT_FWER_P_withinBandStates in PLIEdgeLocalization; separate from NBS component inference'; ...
        'PLI component-mask post-hoc', 'Six group-pair tests on mean PLI extracted from omnibus-significant component masks', 'Use MaxT_FWER_P_acrossMaskPosthocTests in PLIComponentMaskPosthoc'; ...
        'PLI edge-mask post-hoc', 'Six group-pair tests on omnibus-significant edge masks', 'Use MaxT_FWER_P_acrossMaskPosthocTests in PLIEdgeMaskPosthoc'};
    T = cell2table(rows, 'VariableNames', {'AnalysisLevel','StatisticalRole','PrimaryColumnForInterpretation'});
end

function writeIntegratedManuscriptReport(reportFile, cfg, microResults, microPairwiseResults, pliTables)
    fid = fopen(reportFile, 'w');
    if fid < 0
        error('Could not open summary report file for writing: %s', reportFile);
    end
    cleaner = onCleanup(@() fclose(fid));

    fprintf(fid, 'EEG microstate and PLI network statistical report\n');
    fprintf(fid, '==========================================================\n\n');
    fprintf(fid, 'Permutations: %d. Channels: %d. Seed: %d.\n', cfg.pli.nPerm, cfg.expectedChannels, cfg.randomSeed);
    fprintf(fid, 'Part 1. Microstate parameters\n');
    if isempty(microResults)
        fprintf(fid, 'Microstate parameter analysis was not performed.\n\n');
    else
        nSig = sum([microResults.FDRSignificant]);
        fprintf(fid, 'FDR-significant omnibus microstate variables: %d / %d.\n', nSig, numel(microResults));
        if ~isempty(microPairwiseResults)
            fprintf(fid, 'FDR-significant gated microstate pairwise tests: %d / %d.\n\n', sum([microPairwiseResults.FDRSignificant]), numel(microPairwiseResults));
        end
    end

    fprintf(fid, 'Part 2. PLI band-level NPC/NBS\n');
    if isempty(pliTables) || ~isfield(pliTables, 'bandOmnibus') || isempty(pliTables.bandOmnibus)
        fprintf(fid, 'PLI analysis was not performed.\n');
        return;
    end

    B = pliTables.bandOmnibus;
    fprintf(fid, 'Omnibus band-level inference should be reported from MaxT_FWER_P_acrossBands.\n');
    for i = 1:height(B)
        fprintf(fid, '%s: Fisher NPC statistic = %.6f, NPC permutation p = %.6f, max-T FWER p = %.6f, significant = %d.\n', ...
            char(B.Band(i)), B.FisherStatistic(i), B.NPCPermutationP_Uncorrected(i), B.MaxT_FWER_P_acrossBands(i), B.Significant_MaxT_FWER(i));
    end

    if isfield(pliTables, 'componentMaskPosthoc') && ~isempty(pliTables.componentMaskPosthoc) && height(pliTables.componentMaskPosthoc) > 0
        C = pliTables.componentMaskPosthoc;
        if ismember('Significant_MaxT_FWER', C.Properties.VariableNames)
            fprintf(fid, '\nOmnibus-defined component-mask post-hoc tests should be reported from MaxT_FWER_P_acrossMaskPosthocTests.\n');
            for i = 1:height(C)
                if C.Significant_MaxT_FWER(i)
                    fprintf(fid, '%s | %s: t = %.6f, max-T FWER p = %.6f, direction = %s.\n', ...
                        char(C.MaskLabel(i)), char(C.ContrastName(i)), C.T(i), C.MaxT_FWER_P_acrossMaskPosthocTests(i), char(C.Direction(i)));
                end
            end
        end
    end

    if isfield(pliTables, 'edgeMaskPosthoc') && ~isempty(pliTables.edgeMaskPosthoc) && height(pliTables.edgeMaskPosthoc) > 0
        E = pliTables.edgeMaskPosthoc;
        if ismember('Significant_MaxT_FWER', E.Properties.VariableNames)
            fprintf(fid, '\nOmnibus-defined edge-mask post-hoc tests should be reported from MaxT_FWER_P_acrossMaskPosthocTests.\n');
            for i = 1:height(E)
                if E.Significant_MaxT_FWER(i)
                    fprintf(fid, '%s | %s: t = %.6f, max-T FWER p = %.6f, direction = %s.\n', ...
                        char(E.MaskLabel(i)), char(E.ContrastName(i)), E.T(i), E.MaxT_FWER_P_acrossMaskPosthocTests(i), char(E.Direction(i)));
                end
            end
        end
    end

    fprintf(fid, '\nReporting note: PLI component-mask and edge-mask post-hoc tests are fixed-mask explanatory tests restricted to omnibus-significant findings. No contrast-specific pairwise band-level NBS/NPC search is performed in this main pipeline.\n');
end

function out = emptyContextData()
    out = struct('ContextIndex', NaN, 'Band', "", 'StateNumber', NaN, 'StateLabel', "", 'SheetName', "", 'ContextLabel', "", ...
        'Y', [], 'Group', [], 'Education', [], 'SubjectID', strings(0,1), 'EdgeNames', strings(0,1), 'EdgeNodeIdx', [], 'NodeNames', strings(0,1));
end

function out = emptyOmnibusContextResult()
    out = struct('ContextIndex', NaN, 'Band', "", 'StateNumber', NaN, 'StateLabel', "", 'SheetName', "", 'ContextLabel', "", ...
        'NSubjects', NaN, 'NEdges', NaN, 'NNodes', NaN, 'DF1', NaN, 'DF2', NaN, ...
        'ComponentFormingP', NaN, 'ComponentFormingThreshold', NaN, 'NPerm', NaN, 'NComponents', NaN, ...
        'ObservedMaxComponentMetric', NaN, 'ContextNBSP', NaN, ...
        'StateMaxT_FWER_P_withinBand', NaN, 'StateSignificant_withinBand', false, ...
        'BandLevelSignificant', false, 'BandLevelMaxT_FWER_P', NaN, 'BandLevelNPCPermutationP', NaN, ...
        'Components', emptyPLIComponent(), 'MaxComponentNull', [], 'MaxEdgeStatNull', [], ...
        'MaxComponentNull_withinBandStates', [], 'MaxEdgeStatNull_withinBandStates', [], ...
        'EdgeStats', [], 'EdgeNames', strings(0,1), 'NodeNames', strings(0,1), 'EdgeNodeIdx', []);
end

function mask = emptyPosthocMask()
    mask = struct('MaskID', NaN, 'MaskType', "", 'MaskLabel', "", ...
        'Band', "", 'ContextIndex', NaN, 'ContextLabel', "", 'StateLabel', "", ...
        'ComponentID', NaN, 'EdgeIdx', [], 'EdgeName', "", 'NEdges', NaN, 'NNodes', NaN, ...
        'NodeList', "", 'EdgeList', "", ...
        'OmnibusComponent_NBSP_WithinContext', NaN, ...
        'OmnibusComponent_MaxT_FWER_P_withinBandStates', NaN, ...
        'OmnibusEdge_F', NaN, 'OmnibusEdge_UncorrectedP', NaN, ...
        'OmnibusEdge_MaxT_FWER_P_withinBandStates', NaN, ...
        'OmnibusEdge_PartialEtaSquared', NaN, ...
        'State_MaxT_FWER_P_withinBand', NaN, ...
        'Band_MaxT_FWER_P_acrossBands', NaN);
end

function out = emptyMaskPosthocResult()
    out = struct('MaskFamily', "", 'CorrectionFamily', "", ...
        'MaskID', NaN, 'MaskType', "", 'MaskLabel', "", ...
        'Band', "", 'ContextIndex', NaN, 'ContextLabel', "", 'StateLabel', "", ...
        'ComponentID', NaN, 'EdgeName', "", 'NEdges', NaN, 'NNodes', NaN, ...
        'NodeList', "", 'EdgeList', "", ...
        'ContrastName', "", 'Group1', "", 'Group2', "", ...
        'NSubjects', NaN, 'DF', NaN, 'T', NaN, 'AbsT', NaN, ...
        'PParametric', NaN, 'PPermutation_Uncorrected', NaN, ...
        'MaxT_FWER_P', NaN, 'Significant_MaxT_FWER', false, ...
        'AdjustedDifference_Group1MinusGroup2', NaN, 'HedgesG', NaN, 'Direction', "", ...
        'AdjustedMean_HC', NaN, 'AdjustedMean_MDD', NaN, 'AdjustedMean_BD', NaN, 'AdjustedMean_SZ', NaN, ...
        'MSE', NaN, ...
        'OmnibusComponent_NBSP_WithinContext', NaN, ...
        'OmnibusComponent_MaxT_FWER_P_withinBandStates', NaN, ...
        'OmnibusEdge_F', NaN, 'OmnibusEdge_UncorrectedP', NaN, ...
        'OmnibusEdge_MaxT_FWER_P_withinBandStates', NaN, ...
        'OmnibusEdge_PartialEtaSquared', NaN, ...
        'State_MaxT_FWER_P_withinBand', NaN, ...
        'Band_MaxT_FWER_P_acrossBands', NaN);
end

function out = emptyBandOmnibusResult()
    out = struct('Band', "", 'NContexts', NaN, 'ContextIndices', [], 'ContextLabels', "", 'ContextP', [], ...
        'FisherStatistic', NaN, 'FisherChiSquareP_DescriptiveOnly', NaN, 'NPCPermutationP_Uncorrected', NaN, ...
        'MaxT_FWER_P_acrossBands', NaN, 'Significant_MaxT_FWER', false, 'NPerm', NaN, ...
        'MinContextP', NaN, 'NumContexts_P_lt_0p05', NaN, 'NumContexts_P_lt_0p10', NaN);
end

function comp = emptyPLIComponent()
    comp = struct('ComponentID', NaN, 'EdgeIdx', [], 'NodeIdx', [], 'Extent', NaN, 'Intensity', NaN, 'MetricValue', NaN, ...
        'PNBS_WithinContext', NaN, 'PMaxT_withinBandStates', NaN, 'Significant_withinBandStates', false, ...
        'NodeList', "", 'EdgeList', "", ...
        'MeanF', NaN, 'MeanPartialEtaSquared', NaN, 'MeanMSE', NaN);
end

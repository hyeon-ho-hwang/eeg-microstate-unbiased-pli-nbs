% Computes pooled finite-sample-unbiased squared PLI (Vinck et al., 2011) on analytic phase
% extracted from continuous narrow-band signals prior to microstate-label pooling.
function [primaryMat, metrics, stats] = pooled_unbiased_pli2(phaseData, primaryMetric, pairBlockSize)

    if nargin < 2, primaryMetric = 'unbiased_pli2_nonneg'; end
    if nargin < 3, pairBlockSize = 512; end
    validateattributes(phaseData, {'double','single'}, {'2d','real'});
    validateattributes(pairBlockSize, {'numeric'}, {'scalar','finite','positive','integer'});
    [nTime, nChan] = size(phaseData);
    if nChan < 2, error('At least two phase columns are required.'); end
    phasePi = double(cast(pi,'like',phaseData));
    phaseData = double(phaseData);

    rawPLI = nan(nChan, nChan);
    pli2Raw = nan(nChan, nChan);
    pli2Nonneg = nan(nChan, nChan);
    sqrtPli2Nonneg = nan(nChan, nChan);

    if nTime < 2
        rawPLI(1:nChan+1:end) = 0;
        pli2Raw(1:nChan+1:end) = 0;
        pli2Nonneg(1:nChan+1:end) = 0;
        sqrtPli2Nonneg(1:nChan+1:end) = 0;
        metrics = struct('raw_pooled_pli', rawPLI, ...
                         'unbiased_pli2_raw', pli2Raw, ...
                         'unbiased_pli2_nonneg', pli2Nonneg, ...
                         'sqrt_unbiased_pli2', sqrtPli2Nonneg);
        primaryMat = metrics.(primaryMetric);
        stats = struct('NegativePLI2EdgesBeforeTruncation', nan, ...
                       'ProportionNegativePLI2EdgesBeforeTruncation', nan);
        return;
    end

    pairs = nchoosek(1:nChan, 2);
    nPairs = size(pairs, 1);
    pairBlockSize = max(1, min(nPairs, round(pairBlockSize)));

    for bStart = 1:pairBlockSize:nPairs
        bEnd = min(nPairs, bStart + pairBlockSize - 1);
        blockIdx = bStart:bEnd;
        chI = pairs(blockIdx, 1);
        chJ = pairs(blockIdx, 2);

        dPhi = phaseData(:, chI) - phaseData(:, chJ);
        x = sign(sin(dPhi));
        % Exact multiples of pi contribute zero. Compare directly so the
        % closest nonzero lags stay distinct, even at the phase boundaries.
        x(isfinite(dPhi) & dPhi == round(dPhi ./ phasePi) .* phasePi) = 0;

        valid = isfinite(x);
        n = sum(valid, 1);
        x(~valid) = 0;

        sx = sum(x, 1);
        sx2 = sum(x.^2, 1);

        rawVec = nan(1, numel(blockIdx));
        pli2Vec = nan(1, numel(blockIdx));
        ok = n >= 2;

        rawVec(ok) = abs(sx(ok) ./ n(ok));
        pli2Vec(ok) = (sx(ok).^2 - sx2(ok)) ./ (n(ok) .* (n(ok) - 1));
        pli2NonnegVec = max(0, pli2Vec, 'includenan');
        sqrtVec = sqrt(pli2NonnegVec);

        idxUpper = sub2ind([nChan, nChan], chI, chJ);
        idxLower = sub2ind([nChan, nChan], chJ, chI);

        rawPLI(idxUpper) = rawVec(:);
        rawPLI(idxLower) = rawVec(:);
        pli2Raw(idxUpper) = pli2Vec(:);
        pli2Raw(idxLower) = pli2Vec(:);
        pli2Nonneg(idxUpper) = pli2NonnegVec(:);
        pli2Nonneg(idxLower) = pli2NonnegVec(:);
        sqrtPli2Nonneg(idxUpper) = sqrtVec(:);
        sqrtPli2Nonneg(idxLower) = sqrtVec(:);
    end

    rawPLI(1:nChan+1:end) = 0;
    pli2Raw(1:nChan+1:end) = 0;
    pli2Nonneg(1:nChan+1:end) = 0;
    sqrtPli2Nonneg(1:nChan+1:end) = 0;

    metrics = struct();
    metrics.raw_pooled_pli = rawPLI;
    metrics.unbiased_pli2_raw = pli2Raw;
    metrics.unbiased_pli2_nonneg = pli2Nonneg;
    metrics.sqrt_unbiased_pli2 = sqrtPli2Nonneg;

    if ~isfield(metrics, primaryMetric)
        error('Unknown cfg.primaryMetric: %s', primaryMetric);
    end
    primaryMat = metrics.(primaryMetric);

    upperMask = triu(true(nChan), 1);
    upperPli2 = pli2Raw(upperMask);
    negCount = nnz(upperPli2 < 0);
    validCount = nnz(isfinite(upperPli2));
    if validCount == 0
        negProp = nan;
    else
        negProp = negCount / validCount;
    end
    stats = struct();
    stats.NegativePLI2EdgesBeforeTruncation = negCount;
    stats.ProportionNegativePLI2EdgesBeforeTruncation = negProp;
end

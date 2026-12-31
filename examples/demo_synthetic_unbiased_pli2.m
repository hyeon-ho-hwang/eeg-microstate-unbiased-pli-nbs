% demo_synthetic_unbiased_pli2.m
% Exercise the production estimator with simulated phases and known edge cases.
runSyntheticEstimator();

function runSyntheticEstimator()
priorPath = path;
priorRng = rng;
restorePath = onCleanup(@() path(priorPath));
restoreRng = onCleanup(@() rng(priorRng));
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'matlab', 'connectivity'));
rng(42, 'twister');
fs = 128;
T  = 90;
t  = (0:(fs*T - 1)) / fs;

phase_jitter = 0.25 * randn(size(t));
s1 = sin(2*pi*18*t + phase_jitter) + 0.35 * randn(size(t));
s2 = sin(2*pi*18*t + phase_jitter + pi/3) + 0.35 * randn(size(t));
s3 = sin(2*pi*18*t + 2*pi*rand(1) + 1.5*cumsum(0.08*randn(size(t)))) + 0.35 * randn(size(t));

msLabels = randi(5, size(t));
maskA = (msLabels == 1);

phi1 = angle(hilbert(s1));
phi2 = angle(hilbert(s2));
phi3 = angle(hilbert(s3));

phases = [phi1(maskA).', phi2(maskA).', phi3(maskA).'];
[q, metrics] = pooled_unbiased_pli2(phases);
assert(isequal(q,q.') && all(diag(q)==0) && all(q(:)>=0 & q(:)<=1));
assert(q(1,2) > q(1,3) && isequal(q, max(0, metrics.unbiased_pli2_raw)));
assert(isequal(q, pooled_unbiased_pli2(phases, 'unbiased_pli2_nonneg', 1)));
[known, raw] = pooled_unbiased_pli2([pi/2 0; -pi/2 0]);
assert(known(1,2) == 0 && raw.unbiased_pli2_raw(1,2) == -1);
known = pooled_unbiased_pli2([pi/2 0; pi/2 0; 0 0]);
assert(abs(known(1,2) - 1/3) < 1e-14);
for precision = ["double","single"]
    a = cast(pi,precision);
    for lag = [0, a, -a, 2*a, -2*a]
        [qTie, rawTie] = pooled_unbiased_pli2(repmat([lag 0],5,1));
        assert(qTie(1,2) == 0 && rawTie.raw_pooled_pli(1,2) == 0);
    end
    for lag = [a-eps(a),a+eps(a)]
        qNear = pooled_unbiased_pli2(repmat([lag 0],5,1));
        assert(qNear(1,2) == 1);
    end
end
invalid = pooled_unbiased_pli2([pi/2 0; NaN 0]);
assert(isnan(invalid(1,2)));
temporal = microstate_temporal_features([1 1 0 1 2 2 3 3 4 4 5 5], 100);
assert(temporal.MeanDuration_A == 15 && abs(temporal.Coverage_A - 300/11) < 1e-12);
assert(abs(temporal.MeanOccurrence_A - 200/11) < 1e-12);
fprintf('State A, %d samples. Squared PLI after truncation: coupled %.4f, control %.4f.\n', ...
    nnz(maskA), q(1,2), q(1,3));
end

function features = microstate_temporal_features(labels, srate)
% Duration in milliseconds, occurrences per labeled second, and coverage in percent.
validateattributes(labels, {'numeric'}, {'real','vector','nonempty','finite','integer','>=',0,'<=',5});
validateattributes(srate, {'numeric'}, {'real','scalar','finite','positive'});
labels = double(labels(:));
% Zeros interrupt runs and do not contribute to the denominator.
runStart = [true; diff(labels) ~= 0];
validSamples = nnz(labels > 0);
features = table();
states = 'ABCDE';
for k = 1:numel(states)
    samples = nnz(labels == k);
    if samples < 2
        error('Microstate:InsufficientState', 'State %s requires at least two pooled samples for PLI.', states(k));
    end
    appearances = nnz(runStart & labels == k);
    features.(['MeanDuration_' states(k)]) = 1000 * samples / (appearances * srate);
    features.(['MeanOccurrence_' states(k)]) = appearances * srate / validSamples;
    features.(['Coverage_' states(k)]) = 100 * samples / validSamples;
end
end

function avg = averageRepsVariant(measurements, material, nReps, variant)
% avg = averageRepsVariant(measurements, 'air', 3, 'normal')
% avg = averageRepsVariant(measurements, 'air', 3, 'higher')

    names = fieldnames(measurements);

    % Make sure "material" is in the same format as your struct fieldnames
    material = matlab.lang.makeValidName(material);

    % Build regexp pattern for normal vs higher
    switch lower(variant)
        case "higher"
            pat = sprintf('^%s_l_\\d+_higher$', material);
        otherwise % "normal"
            pat = sprintf('^%s_l_\\d+$', material);
    end

    reps = names(~cellfun('isempty', regexp(names, pat, 'once')));

    if isempty(reps)
        error('No reps found for material "%s" with variant "%s".', material, variant);
    end

    % Sort by rep number (_l_1, _l_2, _l_3, ...)
    repNum = cellfun(@(s) sscanf(s, [material '_l_%d']), reps);
    [~, ord] = sort(repNum);
    reps = reps(ord);

    % Keep only first nReps if requested
    if nargin >= 3 && ~isempty(nReps)
        reps = reps(1:min(nReps, numel(reps)));
    end

    % Use first rep's frequency as reference; interpolate if needed
    freqRef = measurements.(reps{1}).freq(:);
    S21stack = zeros(numel(freqRef), numel(reps));

    for i = 1:numel(reps)
        d = measurements.(reps{i});
        f = d.freq(:);
        s = d.S21(:);

        if ~isequal(f, freqRef)
            s = interp1(f, s, freqRef, 'linear', 'extrap');
        end
        S21stack(:, i) = s;
    end

    avg.freq   = freqRef;
    avg.S21    = mean(S21stack, 2);
    avg.S21_dB = 20*log10(abs(avg.S21));
end

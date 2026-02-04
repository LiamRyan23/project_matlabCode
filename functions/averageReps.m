function avg = averageReps(measurements, material, nReps, whichS)
% avg = averageReps(measurements, 'air', 3, 'S21')
%
% Averages repeated measurements named like:
%   air-1, air-2, air-3
%
% Outputs complex average + mag/phase

if nargin < 4 || isempty(whichS)
    whichS = "S21";
end
whichS = upper(string(whichS));

names = fieldnames(measurements);
material = matlab.lang.makeValidName(material);

% Match: material-<number>
pat = sprintf('^%s_\\d+$', material);   % '-' becomes '_' via makeValidName

reps = names(~cellfun('isempty', regexp(names, pat, 'once')));

if isempty(reps)
    error('No reps found for material "%s".', material);
end

% Sort by rep number
repNum = cellfun(@(s) sscanf(s, [material '_%d']), reps);
[~, ord] = sort(repNum);
reps = reps(ord);

% Limit number of reps if requested
if ~isempty(nReps)
    reps = reps(1:min(nReps, numel(reps)));
end

% Reference frequency
freqRef = measurements.(reps{1}).freq(:);
stack = zeros(numel(freqRef), numel(reps));

for i = 1:numel(reps)
    d = measurements.(reps{i});
    f = d.freq(:);
    s = d.(whichS)(:);

    if ~isequal(f, freqRef)
        s = interp1(f, s, freqRef, 'linear', 'extrap');
    end
    stack(:, i) = s;
end

avg.freq = freqRef;
avg.(whichS) = mean(stack, 2);
avg.([char(whichS) '_dB']) = 20*log10(abs(avg.(whichS)));
avg.([char(whichS) '_phase_deg']) = rad2deg(unwrap(angle(avg.(whichS))));
end

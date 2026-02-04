function stats = plotRepeatError(measurements, material, varargin)

p = inputParser;
p.addParameter('Variant', 'normal', @(s)ischar(s) || isstring(s));
p.addParameter('NReps', [], @(x) isempty(x) || (isscalar(x) && x>=1));
p.addParameter('UseDB', true, @(x)islogical(x) && isscalar(x));
p.addParameter('TitlePrefix', '', @(s)ischar(s) || isstring(s));
p.addParameter('PlotPhase', true, @(x)islogical(x) && isscalar(x));   % NEW
p.parse(varargin{:});
opt = p.Results;

variant = lower(string(opt.Variant));

if variant == "both"
    stats.normal = plotRepeatError(measurements, material, ...
        'Variant','normal','NReps',opt.NReps,'UseDB',opt.UseDB,'TitlePrefix',opt.TitlePrefix, ...
        'PlotPhase', opt.PlotPhase);
    stats.higher = plotRepeatError(measurements, material, ...
        'Variant','higher','NReps',opt.NReps,'UseDB',opt.UseDB,'TitlePrefix',opt.TitlePrefix, ...
        'PlotPhase', opt.PlotPhase);
    return;
end

names = fieldnames(measurements);
mat = matlab.lang.makeValidName(material);

switch variant
    case "higher"
        pat = sprintf('^%s_l_\\d+_higher$', mat);
        variantLabel = "higher";
    otherwise
        pat = sprintf('^%s_l_\\d+$', mat);
        variantLabel = "normal";
end

reps = names(~cellfun('isempty', regexp(names, pat, 'once')));
if isempty(reps)
    error('No reps found for "%s" variant "%s".', mat, variantLabel);
end

repNum = cellfun(@(s) sscanf(s, [mat '_l_%d']), reps);
[~, ord] = sort(repNum);
reps = reps(ord);

if ~isempty(opt.NReps)
    reps = reps(1:min(opt.NReps, numel(reps)));
end

freqRef = measurements.(reps{1}).freq(:);
Y  = zeros(numel(freqRef), numel(reps));   % magnitude in dB or linear
PH = zeros(numel(freqRef), numel(reps));   % NEW: phase (deg), unwrapped

for i = 1:numel(reps)
    d = measurements.(reps{i});
    f = d.freq(:);
    s = d.S21(:);   % complex

    if ~isequal(f, freqRef)
        s = interp1(f, s, freqRef, 'linear', 'extrap');  % complex interp
    end

    % Magnitude
    if opt.UseDB
        Y(:,i) = 20*log10(abs(s));
    else
        Y(:,i) = abs(s);
    end

    % Phase (deg), unwrap along frequency
    PH(:,i) = unwrap(angle(s)) * (180/pi);
end

% Mag stats
mu = mean(Y, 2);
sig = std(Y, 0, 2);
dev = Y - mu;
maxAbsDev = max(abs(dev), [], 2);
rmsDev = sqrt(mean(dev.^2, 2));

stats.material = char(mat);
stats.variant  = char(variantLabel);
stats.reps     = reps;
stats.freq     = freqRef;

stats.mean     = mu;
stats.sigma    = sig;
stats.maxAbsDev= maxAbsDev;
stats.rmsDev   = rmsDev;

stats.agg.maxAbsDev_overall = max(maxAbsDev);
stats.agg.rmsDev_overall    = sqrt(mean(rmsDev.^2));
stats.agg.meanSigma_overall = mean(sig);

%% Plot 1: all repeats + mean (magnitude)
figure; hold on; grid on;
for i = 1:numel(reps)
    plot(freqRef/1e9, Y(:,i), 'DisplayName', sprintf('Rep %d', i));
end
xlabel('Frequency (GHz)');
if opt.UseDB
    ylabel('|S_{21}| (dB)');
else
    ylabel('|S_{21}| (linear)');
end
title(sprintf('%s%s – %s (%s): all repeats', ...
    string(opt.TitlePrefix), ternary(opt.TitlePrefix~="", " ", ""), mat, variantLabel));
legend('show');

%% Plot 2: deviation from mean with ±1σ band (magnitude)
figure; hold on; grid on;
plot(freqRef/1e9, +sig, 'k--', 'DisplayName','+1\sigma');
plot(freqRef/1e9, -sig, 'k--', 'DisplayName','-1\sigma');
for i = 1:numel(reps)
    plot(freqRef/1e9, dev(:,i), 'DisplayName', sprintf('Rep %d - mean', i));
end
xlabel('Frequency (GHz)');
if opt.UseDB
    ylabel('Deviation in |S_{21}| (dB)');
else
    ylabel('Deviation in |S_{21}| (linear)');
end
title(sprintf('%s (%s): deviation from mean', mat, variantLabel));
legend('show');

%% NEW: Phase plots + stats
if opt.PlotPhase
    muPh  = mean(PH, 2);
    sigPh = std(PH, 0, 2);
    devPh = PH - muPh;

    maxAbsDevPh = max(abs(devPh), [], 2);
    rmsDevPh    = sqrt(mean(devPh.^2, 2));

    stats.phase.deg = PH;
    stats.phase.mean = muPh;
    stats.phase.sigma = sigPh;
    stats.phase.maxAbsDev = maxAbsDevPh;
    stats.phase.rmsDev = rmsDevPh;

    stats.phase.agg.maxAbsDev_overall = max(maxAbsDevPh);
    stats.phase.agg.rmsDev_overall    = sqrt(mean(rmsDevPh.^2));
    stats.phase.agg.meanSigma_overall = mean(sigPh);

    % Plot 3: all repeats + mean (phase)
    figure; hold on; grid on;
    for i = 1:numel(reps)
        plot(freqRef/1e9, PH(:,i), 'DisplayName', sprintf('Rep %d', i));
    end
    % plot(freqRef/1e9, muPh, 'k', 'LineWidth', 1.8, 'DisplayName','Mean');
    xlabel('Frequency (GHz)');
    ylabel('∠S_{21} (deg, unwrapped)');
    title(sprintf('%s%s – %s (%s): phase', ...
        string(opt.TitlePrefix), ternary(opt.TitlePrefix~="", " ", ""), mat, variantLabel));
    legend('show');

    % Plot 4: phase deviation from mean with ±1σ band
    figure; hold on; grid on;
    plot(freqRef/1e9, +sigPh, 'k--', 'DisplayName','+1\sigma');
    plot(freqRef/1e9, -sigPh, 'k--', 'DisplayName','-1\sigma');
    for i = 1:numel(reps)
        plot(freqRef/1e9, devPh(:,i), 'DisplayName', sprintf('Rep %d - mean', i));
    end
    xlabel('Frequency (GHz)');
    ylabel('Phase deviation (deg)');
    title(sprintf('%s (%s): phase deviation from mean', mat, variantLabel));
    legend('show');
end

%% Print summary
fprintf('\nRepeatability summary: %s (%s)\n', mat, variantLabel);
fprintf('  #reps used: %d\n', numel(reps));

if opt.UseDB
    fprintf('  Overall max |dev|: %.3f dB\n', stats.agg.maxAbsDev_overall);
    fprintf('  Overall RMS dev  : %.3f dB\n', stats.agg.rmsDev_overall);
    fprintf('  Mean 1σ across band: %.3f dB\n', stats.agg.meanSigma_overall);
else
    fprintf('  Overall max |dev|: %.6f\n', stats.agg.maxAbsDev_overall);
    fprintf('  Overall RMS dev  : %.6f\n', stats.agg.rmsDev_overall);
    fprintf('  Mean 1σ across band: %.6f\n', stats.agg.meanSigma_overall);
end

if opt.PlotPhase
    fprintf('  Phase (unwrapped):\n');
    fprintf('    Overall max |dev|: %.3f deg\n', stats.phase.agg.maxAbsDev_overall);
    fprintf('    Overall RMS dev  : %.3f deg\n', stats.phase.agg.rmsDev_overall);
    fprintf('    Mean 1σ across band: %.3f deg\n', stats.phase.agg.meanSigma_overall);
end

end

function out = ternary(cond, a, b)
if cond
    out = a;
else
    out = b;
end
end

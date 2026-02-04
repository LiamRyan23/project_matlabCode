function main_analysis()
% MAIN_ANALYSIS - interactive command-window plotting for VNA datasets
%
% Expected filename style:
%   air-1.s2p, air-2.s2p, ...
%   G5050-1.s2p, G5050-2.s2p, ...
%
% Requires on MATLAB path:
%   importVNA.m
%   averageReps.m

close all; clc;

addpath(genpath(fullfile(pwd, 'functions')));
%% ---- Pick folder and load data
folder = uigetdir(pwd, 'Select folder containing VNA files (.s2p/.csv)');
if folder == 0
    disp('Cancelled.');
    return;
end

files = [dir(fullfile(folder, '*.s2p')); dir(fullfile(folder, '*.s1p')); dir(fullfile(folder, '*.csv'))];
if isempty(files)
    error('No .s2p or .csv files found in: %s', folder);
end

measurements = struct();
for k = 1:numel(files)
    [~, name] = fileparts(files(k).name);
    cleanName = matlab.lang.makeValidName(name); % "air-1" -> "air_1"
    measurements.(cleanName) = importVNA(fullfile(folder, files(k).name));
end

disp("Loaded files:");
disp(string({files.name})');

%% ---- Interactive menu loop
while true
    fprintf('\n================ VNA Analysis Menu ================\n');
    fprintf('1) List available materials & reps\n');
    fprintf('2) Plot ALL reps for a material (mag + phase)\n');
    fprintf('3) Plot AVERAGE traces for multiple materials (compare)\n');
    fprintf('4) Compare TWO specific measurements (mag + phase)\n');
    fprintf('5) Repeatability summary plot for a material (mag + phase spread)\n');
    fprintf('0) Exit\n');
    choice = input('Select an option: ');

    if isempty(choice); continue; end
    if choice == 0
        disp('Done.');
        break;
    end

    switch choice
        case 1
            listMaterials(measurements);

        case 2
            mat = input("Material name (e.g., air, water, G5050): ", 's');
            sparam = askSparam(measurements, mat);
            plotAllReps(measurements, mat, sparam);

        case 3
            mats = input("Materials (comma-separated, e.g., G5050,G8O20,air): ", 's');
            mats = strtrim(split(mats, ','));
            nReps = input("How many reps to average (e.g., 3): ");
            sparam = askSparam(measurements);   
            plotAverages(measurements, mats, nReps, sparam);

        case 4
            name1 = input("Measurement 1 (e.g., air-1): ", 's');
            name2 = input("Measurement 2 (e.g., air-3): ", 's');
            sparam = askSparam(measurements);
            compareTwo(measurements, name1, name2, sparam);

        case 5
            mat = input("Material name (e.g., air, water, G5050): ", 's');
            sparam = askSparam(measurements, mat);
            repeatabilityPlot(measurements, mat, sparam);

        otherwise
            fprintf('Unknown option.\n');
    end
end
end

%% =================== Helper functions (robust) ===================

function sparam = askSparam(measurements, material)
% askSparam(measurements) or askSparam(measurements, material)
% Lists only S-parameters that exist in the loaded data (optionally for a material).

    if nargin < 2 || isempty(material)
        keys = fieldnames(measurements);
    else
        keys = getRepsForMaterial(measurements, material, ""); % no required S-param
    end

    avail = availableSparams(measurements, keys);

    if isempty(avail)
        error("No S-parameter fields found in the selected data.");
    end

    fprintf("Available S-parameters: %s\n", strjoin(avail, "/"));
    sparam = upper(string(input("S-parameter: ", 's')));

    if ~any(sparam == avail)
        error("Invalid S-parameter. Choose one of: %s", strjoin(avail, ", "));
    end
end

function listMaterials(measurements)
    names = fieldnames(measurements);
    base = regexprep(names, '_\d+$', '');
    u = unique(base);

    fprintf('\nMaterials found:\n');
    for i = 1:numel(u)
        reps = names(strcmp(base, u{i}));

        % rep numbers (if any)
        repNums = cellfun(@(s) sscanf(s, [u{i} '_%d']), reps);
        repNums = sort(repNums);

        % which S-params exist for this material?
        avail = availableSparams(measurements, reps);

        fprintf('  %-12s reps: %-12s  S: %s\n', u{i}, mat2str(repNums), strjoin(avail, ', '));
    end
end

function reps = getRepsForMaterial(measurements, material, requiredSparam)
% getRepsForMaterial(measurements, "air")
% getRepsForMaterial(measurements, "air", "S21")  -> only reps that have S21

    names = fieldnames(measurements);
    material = matlab.lang.makeValidName(material);
    pat = sprintf('^%s_\\d+$', material);

    reps = names(~cellfun('isempty', regexp(names, pat, 'once')));
    if isempty(reps)
        error('No reps found for material "%s".', material);
    end

    repNum = cellfun(@(s) sscanf(s, [material '_%d']), reps);
    [~, ord] = sort(repNum);
    reps = reps(ord);

    % Filter by required S-parameter if provided
    if nargin >= 3 && strlength(string(requiredSparam)) > 0
        requiredSparam = upper(string(requiredSparam));
        keep = false(size(reps));
        for i = 1:numel(reps)
            d = measurements.(reps{i});
            keep(i) = isfield(d, requiredSparam);
        end
        reps = reps(keep);

        if isempty(reps)
            error('Material "%s" found, but none of its reps contain "%s".', material, requiredSparam);
        end
    end
end

function plotAllReps(measurements, material, sparam)
    sparam = upper(string(sparam));
    reps = getRepsForMaterial(measurements, material, sparam);

    figure('Name', sprintf('%s %s reps', material, sparam)); clf;
    tiledlayout(2,1);

    % --- Magnitude
    nexttile; hold on; grid on;
    for i = 1:numel(reps)
        d = measurements.(reps{i});

        if ~isfield(d, sparam)
            fprintf("Skipping %s (no %s)\n", reps{i}, sparam);
            continue;
        end

        plot(d.freq/1e9, 20*log10(abs(d.(sparam))), ...
            'DisplayName', strrep(reps{i},'_','-'));
    end
    xlabel('Frequency (GHz)'); ylabel(sprintf('|%s| (dB)', sparam));
    title(sprintf('%s: %s magnitude (all reps)', material, sparam));
    legend('show');

    % --- Phase
    nexttile; hold on; grid on;
    for i = 1:numel(reps)
        d = measurements.(reps{i});

        if ~isfield(d, sparam)
            fprintf("Skipping %s (no %s)\n", reps{i}, sparam);
            continue;
        end

        plot(d.freq/1e9, rad2deg(unwrap(angle(d.(sparam)))), ...
            'DisplayName', strrep(reps{i},'_','-'));
    end
    xlabel('Frequency (GHz)'); ylabel('Phase (deg)');
    title(sprintf('%s: %s phase (all reps)', material, sparam));
    legend('show');
end

function plotAverages(measurements, materials, nReps, sparam)
    sparam = upper(string(sparam));

    figure('Name', sprintf('Averages %s', sparam)); clf;
    tiledlayout(2,1);

    % --- Magnitude
    nexttile; hold on; grid on;
    for i = 1:numel(materials)
        mat = strtrim(materials{i});
        avg = averageReps(measurements, mat, nReps, sparam); % your updated averageReps should filter missing reps
        plot(avg.freq/1e9, avg.(sparam + "_dB"), 'DisplayName', mat);
    end
    xlabel('Frequency (GHz)'); ylabel(sprintf('|%s| (dB)', sparam));
    title(sprintf('Average magnitude (%s), n=%d', sparam, nReps));
    legend('show');

    % --- Phase
    nexttile; hold on; grid on;
    for i = 1:numel(materials)
        mat = strtrim(materials{i});
        avg = averageReps(measurements, mat, nReps, sparam);
        plot(avg.freq/1e9, avg.(sparam + "_phase_deg"), 'DisplayName', mat);
    end
    xlabel('Frequency (GHz)'); ylabel('Phase (deg)');
    title(sprintf('Average phase (%s), n=%d', sparam, nReps));
    legend('show');
end

function compareTwo(measurements, name1, name2, sparam)
    sparam = upper(string(sparam));
    key1 = matlab.lang.makeValidName(name1);
    key2 = matlab.lang.makeValidName(name2);

    if ~isfield(measurements, key1)
        error('Not found: %s', name1);
    end
    if ~isfield(measurements, key2)
        error('Not found: %s', name2);
    end

    d1 = measurements.(key1);
    d2 = measurements.(key2);

    if ~isfield(d1, sparam)
        error('%s does not contain %s.', name1, sparam);
    end
    if ~isfield(d2, sparam)
        error('%s does not contain %s.', name2, sparam);
    end

    f = d1.freq(:);
    s1 = d1.(sparam)(:);
    s2 = d2.(sparam)(:);

    if ~isequal(d2.freq(:), f)
        s2 = interp1(d2.freq(:), s2, f, 'linear', 'extrap');
    end

    figure('Name', sprintf('Compare %s', sparam)); clf;
    tiledlayout(2,1);

    nexttile; hold on; grid on;
    plot(f/1e9, 20*log10(abs(s1)), 'DisplayName', strrep(key1,'_','-'));
    plot(f/1e9, 20*log10(abs(s2)), 'DisplayName', strrep(key2,'_','-'));
    xlabel('Frequency (GHz)'); ylabel(sprintf('|%s| (dB)', sparam));
    title(sprintf('Magnitude compare (%s)', sparam));
    legend('show');

    nexttile; hold on; grid on;
    plot(f/1e9, rad2deg(unwrap(angle(s1))), 'DisplayName', strrep(key1,'_','-'));
    plot(f/1e9, rad2deg(unwrap(angle(s2))), 'DisplayName', strrep(key2,'_','-'));
    xlabel('Frequency (GHz)'); ylabel('Phase (deg)');
    title(sprintf('Phase compare (%s)', sparam));
    legend('show');
end

function repeatabilityPlot(measurements, material, sparam)
    sparam = upper(string(sparam));
    reps = getRepsForMaterial(measurements, material, sparam);

    % Find first rep that actually has the trace (should be all after filtering)
    d0 = measurements.(reps{1});
    fref = d0.freq(:);

    magStack = [];
    phStack  = [];

    for i = 1:numel(reps)
        d = measurements.(reps{i});
        if ~isfield(d, sparam)
            fprintf("Skipping %s (no %s)\n", reps{i}, sparam);
            continue;
        end

        s = d.(sparam)(:);
        if ~isequal(d.freq(:), fref)
            s = interp1(d.freq(:), s, fref, 'linear', 'extrap');
        end

        magStack(:,end+1) = 20*log10(abs(s)); %#ok<AGROW>
        phStack(:,end+1)  = rad2deg(unwrap(angle(s))); %#ok<AGROW>
    end

    if isempty(magStack)
        error('No usable reps for %s (%s).', material, sparam);
    end

    magMu  = mean(magStack,2);
    magSig = std(magStack,0,2);
    phMu   = mean(phStack,2);
    phSig  = std(phStack,0,2);

    figure('Name', sprintf('%s repeatability %s', material, sparam)); clf;
    tiledlayout(2,1);

    nexttile; hold on; grid on;
    plot(fref/1e9, magMu, 'DisplayName','Mean');
    plot(fref/1e9, magMu+magSig, '--', 'DisplayName','Mean+1σ');
    plot(fref/1e9, magMu-magSig, '--', 'DisplayName','Mean-1σ');
    xlabel('Frequency (GHz)'); ylabel(sprintf('|%s| (dB)', sparam));
    title(sprintf('%s: %s repeatability (magnitude)', material, sparam));
    legend('show');

    nexttile; hold on; grid on;
    plot(fref/1e9, phMu, 'DisplayName','Mean');
    plot(fref/1e9, phMu+phSig, '--', 'DisplayName','Mean+1σ');
    plot(fref/1e9, phMu-phSig, '--', 'DisplayName','Mean-1σ');
    xlabel('Frequency (GHz)'); ylabel('Phase (deg)');
    title(sprintf('%s: %s repeatability (phase)', material, sparam));
    legend('show');

    fprintf('\nRepeatability summary: %s %s\n', material, sparam);
    fprintf('  Mean σ (mag, dB): %.4f\n', mean(magSig));
    fprintf('  Mean σ (phase, deg): %.4f\n', mean(phSig));
end

%% --------- tiny utility: discover available S-params ----------
function avail = availableSparams(measurements, keys)
    candidates = ["S11","S21","S12","S22"];
    present = false(size(candidates));
    for i = 1:numel(keys)
        d = measurements.(keys{i});
        for k = 1:numel(candidates)
            if isfield(d, candidates(k))
                present(k) = true;
            end
        end
    end
    avail = candidates(present);
end
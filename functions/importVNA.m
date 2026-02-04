function data = importVNA(filename)
% importVNA  Import VNA exports:
%   - CSV (R&S semicolon, header contains db:/ang: labels)
%   - Touchstone .s2p (RI/MA/DB)
%   - Touchstone .s1p (RI/MA/DB)
%
% Output always includes:
%   data.freq (Hz)
% and whichever S-params are available as complex vectors:
%   data.S11, data.S21, data.S12, data.S22
% plus convenience:
%   data.Sxx_dB, data.Sxx_deg for those present.

    [~,~,ext] = fileparts(filename);
    ext = lower(ext);

    switch ext
        case '.csv'
            data = import_csv_rs_traces(filename);

        case '.s2p'
            data = import_touchstone(filename, 2);

        case '.s1p'
            data = import_touchstone(filename, 1);

        otherwise
            error('Unsupported file type "%s". Expected .csv, .s1p, or .s2p', ext);
    end
end

%% ================= CSV (R&S-style) =================
function data = import_csv_rs_traces(filename)
    txt = fileread(filename);
    lines = regexp(txt, '\r\n|\n|\r', 'split');

    headerLine = "";
    headerIdx = 0;
    for i = 1:numel(lines)
        L = strtrim(lines{i});
        if isempty(L); continue; end
        if startsWith(L, "#") || startsWith(L, "!"); continue; end
        headerLine = L;
        headerIdx = i;
        break;
    end
    if headerIdx == 0
        error("Could not find header line in %s", filename);
    end

    hdr = split(string(headerLine), ";");
    hdr = hdr(hdr ~= "");

    M = readmatrix(filename, 'Delimiter',';', 'CommentStyle','#');

    if ~isempty(M) && (all(isnan(M(:,end))) || all(M(:,end)==0))
        M(:,end) = [];
    end

    data = struct();
    data.freq = M(:,1);

    sparams = ["S11","S12","S21","S22"];

    % Support either "ang" or "deg" for phase labels
    for sp = sparams
        dbIdx  = find(contains(lower(hdr), "db:")  & contains(upper(hdr), sp), 1, 'first');
        angIdx = find((contains(lower(hdr), "ang:") | contains(lower(hdr), "deg:")) ...
                      & contains(upper(hdr), sp), 1, 'first');

        if ~isempty(dbIdx) && ~isempty(angIdx)
            dB  = M(:, dbIdx);
            deg = M(:, angIdx);
            data.(sp) = 10.^(dB/20) .* exp(1j*deg2rad(deg));
            data = addHelpers(data, sp);       
        end
    end

    % Back-compat: if no header mapping worked, assume old format freq;S21_dB;S21_deg
    if ~isfield(data, "S21") && size(M,2) >= 3
        dB  = M(:,2);
        deg = M(:,3);
        data.S21 = 10.^(dB/20) .* exp(1j*deg2rad(deg));
        data = addHelpers(data, "S21");         
    end
end



%% ================= Touchstone (.s1p/.s2p) =================
function data = import_touchstone(filename, nPorts)
% Supports RI, MA, DB. Assumes single-line per frequency (common for VNAs).

    fid = fopen(filename,'r');
    if fid < 0
        error('Cannot open %s', filename);
    end
    c = onCleanup(@() fclose(fid));

    fmt = ""; % RI, MA, DB
    freqUnit = "HZ";

    % Defaults
    data = struct();
    freq = [];

    % Storage
    S11=[]; S21=[]; S12=[]; S22=[];

    while true
        line = fgetl(fid);
        if ~ischar(line); break; end
        line = strtrim(line);
        if isempty(line); continue; end

        if startsWith(line,'!')
            continue;
        end

        if startsWith(line,'#')
            % Example: # HZ S RI R 50
            toks = split(upper(string(line)));
            toks(toks=="") = [];
            % Look for unit and format tokens
            if any(toks=="HZ"), freqUnit="HZ";
            elseif any(toks=="KHZ"), freqUnit="KHZ";
            elseif any(toks=="MHZ"), freqUnit="MHZ";
            elseif any(toks=="GHZ"), freqUnit="GHZ";
            end

            if any(toks=="RI"), fmt="RI";
            elseif any(toks=="MA"), fmt="MA";
            elseif any(toks=="DB"), fmt="DB";
            end
            continue;
        end

        vals = sscanf(line,'%f');
        if isempty(vals)
            continue;
        end

        f = vals(1);
        f = applyFreqUnit(f, freqUnit);

        if nPorts == 1
            % freq + 2 numbers
            if numel(vals) < 3, continue; end
            c11 = pairToComplex(vals(2), vals(3), fmt);
            freq(end+1,1) = f; %#ok<AGROW>
            S11(end+1,1)  = c11;

        else
            % 2-port: freq + 8 numbers (S11 S21 S12 S22, each has 2 values)
            if numel(vals) < 9, continue; end
            c11 = pairToComplex(vals(2), vals(3), fmt);
            c21 = pairToComplex(vals(4), vals(5), fmt);
            c12 = pairToComplex(vals(6), vals(7), fmt);
            c22 = pairToComplex(vals(8), vals(9), fmt);

            freq(end+1,1) = f; %#ok<AGROW>
            S11(end+1,1)  = c11;
            S21(end+1,1)  = c21;
            S12(end+1,1)  = c12;
            S22(end+1,1)  = c22;
        end
    end

    data.freq = freq;
    if ~isempty(S11), data.S11 = S11; data = addHelpers(data,"S11"); end
    if ~isempty(S21), data.S21 = S21; data = addHelpers(data,"S21"); end
    if ~isempty(S12), data.S12 = S12; data = addHelpers(data,"S12"); end
    if ~isempty(S22), data.S22 = S22; data = addHelpers(data,"S22"); end


end

function fHz = applyFreqUnit(f, unit)
    switch unit
        case "HZ",  fHz = f;
        case "KHZ", fHz = f * 1e3;
        case "MHZ", fHz = f * 1e6;
        case "GHZ", fHz = f * 1e9;
        otherwise,  fHz = f;
    end
end

function c = pairToComplex(a, b, fmt)
    switch fmt
        case "RI"
            c = a + 1j*b;
        case "MA"
            c = a .* exp(1j*deg2rad(b));
        case "DB"
            c = 10.^(a/20) .* exp(1j*deg2rad(b));
        otherwise
            % Fall back: many files are RI
            c = a + 1j*b;
    end
end

function data = addHelpers(data, sp)
    % Add *_dB and *_deg fields if sp exists
    if isfield(data, sp)
        z = data.(sp);
        data.(sp + "_dB")  = 20*log10(abs(z));
        data.(sp + "_deg") = rad2deg(angle(z));
    end
end

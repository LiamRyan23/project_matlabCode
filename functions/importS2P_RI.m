function d = importS2P_RI(filename)
% importS2P_RI  Read Touchstone .s2p in RI format (# HZ S RI R 50)
% Returns struct with fields: freq, S11, S21, S12, S22 (complex vectors)

fid = fopen(filename, 'r');
if fid < 0
    error('Cannot open %s', filename);
end
c = onCleanup(@() fclose(fid));

freq = [];
S11 = []; S21 = []; S12 = []; S22 = [];

while true
    line = fgetl(fid);
    if ~ischar(line); break; end
    line = strtrim(line);
    if isempty(line); continue; end

    % Skip comments
    if startsWith(line, '!')
        continue;
    end

    % Header
    if startsWith(line, '#')
        % You can optionally parse and validate tokens here
        % For now we assume RI as in your example.
        continue;
    end

    % Data line: expect 9 numbers (freq + 8 vals)
    vals = sscanf(line, '%f');
    if numel(vals) < 9
        % Could be continuation lines in some Touchstone files; ignore for now
        continue;
    end

    f  = vals(1);
    s11 = vals(2) + 1i*vals(3);
    s21 = vals(4) + 1i*vals(5);
    s12 = vals(6) + 1i*vals(7);
    s22 = vals(8) + 1i*vals(9);

    freq(end+1,1) = f; %#ok<AGROW>
    S11(end+1,1)  = s11;
    S21(end+1,1)  = s21;
    S12(end+1,1)  = s12;
    S22(end+1,1)  = s22;
end

d = struct();
d.freq = freq;
d.S11  = S11;
d.S21  = S21;
d.S12  = S12;
d.S22  = S22;
end

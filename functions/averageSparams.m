function avg = averageSparams(measurements, groupName)
    
    allNames = fieldnames(measurements);

    prefix = sprintf('%s_gl_', groupName);
    isGroup  = startsWith(allNames, prefix);
    repNames = allNames(isGroup);
    nReps    = numel(repNames);


    d1    = measurements.(repNames{1});
    freq  = d1.freq(:).';          
    nFreq = numel(freq);

    all_S11 = complex(zeros(nReps, nFreq));
    all_S12 = complex(zeros(nReps, nFreq));
    all_S21 = complex(zeros(nReps, nFreq));
    all_S22 = complex(zeros(nReps, nFreq));

    for i = 1:nReps
        name = repNames{i};
        d = measurements.(name);

        rowS11 = reshape(d.S11, 1, []);
        rowS12 = reshape(d.S12, 1, []);
        rowS21 = reshape(d.S21, 1, []);
        rowS22 = reshape(d.S22, 1, []);

        all_S11(i, :) = rowS11;
        all_S12(i, :) = rowS12;
        all_S21(i, :) = rowS21;
        all_S22(i, :) = rowS22;
    end

    S11_avg = mean(all_S11, 1);
    S12_avg = mean(all_S12, 1);
    S21_avg = mean(all_S21, 1);
    S22_avg = mean(all_S22, 1);

    avg.freq   = freq.';

    avg.S11    = S11_avg;
    avg.S12    = S12_avg;
    avg.S21    = S21_avg;
    avg.S22    = S22_avg;
end
function data = importS(filename)
    T = readtable(filename);
 
    T.Properties.VariableNames = strrep(T.Properties.VariableNames, ' ', '_');

    data.freq = T{:, 1};
    data.S11 = T{:,2};
    data.S12 = T{:,3};
    data.S21 = T{:,4};
    data.S22 = T{:,5};
end

%% diagFND07_RelativeAlpha_PowerStats_Corrected20s
% Between-group comparisons of participant-level relative alpha power.
% Group medians and quartiles are reported in percent (PCT).

clearvars

scriptFolder = fileparts(mfilename('fullpath'));
if isempty(scriptFolder)
    scriptFolder = pwd;
end

inputStem = "BiomarkerSummaryTable_EyesClosed_Corrected20s_ExpandedElectrodes";
inputFile = fullfile(scriptFolder, inputStem + ".xlsx");

if ~isfile(inputFile)
    inputFile = fullfile(scriptFolder, inputStem + ".csv");
end

if ~isfile(inputFile)
    [file, folder] = uigetfile( ...
        {'*.xlsx;*.csv', 'Excel and CSV files (*.xlsx, *.csv)'}, ...
        'Select the expanded eyes-closed biomarker table', scriptFolder);
    if isequal(file, 0)
        return
    end
    inputFile = fullfile(folder, file);
end

T = readtable(inputFile, 'VariableNamingRule', 'preserve');
electrodes = ["P10", "T8", "P8", "P4"];
required = ["SubjectID", "Group", "RelAlpha_" + electrodes];
missing = setdiff(required, string(T.Properties.VariableNames));
if ~isempty(missing)
    error('Missing columns: %s', char(strjoin(missing, ', ')));
end

subjectID = strtrim(string(T.SubjectID));
isSubject = startsWith(subjectID, "sub-", 'IgnoreCase', true);
T = T(isSubject, :);
subjectID = subjectID(isSubject);

if isempty(T) || numel(unique(lower(subjectID))) ~= height(T)
    error('Expected one row per participant with a unique sub- ID.');
end

group = upper(strtrim(string(T.Group)));
group(ismember(group, ["FS", "FDS", "FND"])) = "FDS";
comparators = ["Epilepsy", "Syncope"];

results = table();
for comparator = comparators
    for electrode = electrodes
        column = "RelAlpha_" + electrode;
        values = T.(column);
        if ~isnumeric(values)
            values = str2double(string(values));
        end

        fds = values(group == "FDS" & isfinite(values));
        other = values(group == upper(comparator) & isfinite(values));
        if isempty(fds) || isempty(other)
            error('Missing usable values for %s, FDS vs %s.', ...
                char(electrode), char(comparator));
        end

        nFDS = numel(fds);
        nOther = numel(other);
        pooled = [fds; other];

        if all(pooled == pooled(1))
            p = 1;
            uFDS = nFDS * nOther / 2;
        else
            [p, ~, stats] = ranksum(fds, other, 'tail', 'both');
            uFDS = stats.ranksum - nFDS * (nFDS + 1) / 2;
        end

        % Positive delta means FDS values tend to be higher.
        cliffsDelta = 2 * uFDS / (nFDS * nOther) - 1;
        fdsQuartiles = 100 * prctile(fds, [25 75]);
        otherQuartiles = 100 * prctile(other, [25 75]);

        row = table(electrode, "FDS vs " + comparator, nFDS, nOther, ...
            100 * median(fds), fdsQuartiles(1), fdsQuartiles(2), ...
            100 * median(other), otherQuartiles(1), otherQuartiles(2), ...
            uFDS, cliffsDelta, p, ...
            'VariableNames', {'Electrode', 'Comparison', ...
            'N_FDS', 'N_Comparator', ...
            'Median_FDS_Pct', 'Q1_FDS_Pct', 'Q3_FDS_Pct', ...
            'Median_Comparator_Pct', 'Q1_Comparator_Pct', ...
            'Q3_Comparator_Pct', 'U_FDS', 'CliffsDelta', 'P_Raw'});
        results = [results; row];
    end
end

results.P_Bonferroni_WithinContrast4 = ...
    min(1, results.P_Raw * numel(electrodes));
results.P_Bonferroni_All8 = min(1, results.P_Raw * height(results));

outputFile = fullfile(scriptFolder, ...
    'RelativeAlpha_MannWhitney_EyesClosed_Corrected20s.xlsx');
writetable(results, outputFile);
disp(results)
fprintf('\nResults saved to %s\n', outputFile);
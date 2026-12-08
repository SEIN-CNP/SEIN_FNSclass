%% diagFND06_PLI_ConnectivityStats_Corrected20s.m
% Tests each sensorimotor-rTPJ PLI connection separately using only the
% validated corrected 20-second eyes-closed biomarker CSV.
%
% Analyses:
%   C3-P10, C3-T8, Cz-P10, Cz-T8, C4-P10, and C4-T8 PLI
%   FS vs epilepsy and FS vs syncope (two-sided Mann-Whitney U/ranksum)
%
% Outputs:
%   - Six pathway-specific PNG boxplots with individual participant values
%   - One aggregated sensorimotor-rTPJ PNG boxplot
%   - One CSV containing descriptive statistics, raw p-values, Holm-adjusted
%     p-values, Bonferroni-adjusted p-values, and effect sizes
%
% This script never opens raw EEG and never performs event selection/cropping.

clear; close all; clc;

%% 1. LOCATE AND READ THE CORRECTED CSV
[inputFile, outputFolder] = locateCorrectedCSV( ...
    'Corrected20s_PLI_ConnectivityStats');

T = readtable(inputFile, ...
    'TextType', 'string', ...
    'VariableNamingRule', 'preserve');

metrics = [ ...
    "PLI_C3_P10", "PLI_C3_T8", ...
    "PLI_Cz_P10", "PLI_Cz_T8", ...
    "PLI_C4_P10", "PLI_C4_T8"];
aggregateMetric = "PLI_Global_SM_rTPJ";
metricLabels = [ ...
    "Sensorimotor-rTPJ connectivity: C3-P10", ...
    "Sensorimotor-rTPJ connectivity: C3-T8", ...
    "Sensorimotor-rTPJ connectivity: Cz-P10", ...
    "Sensorimotor-rTPJ connectivity: Cz-T8", ...
    "Sensorimotor-rTPJ connectivity: C4-P10", ...
    "Sensorimotor-rTPJ connectivity: C4-T8"];
requiredVariables = ["SubjectID", "Group", metrics, aggregateMetric];

missingVariables = setdiff(requiredVariables, string(T.Properties.VariableNames));
if ~isempty(missingVariables)
    error('The corrected CSV is missing: %s', strjoin(missingVariables, ', '));
end

T.SubjectID = strtrim(string(T.SubjectID));
T.Group = strtrim(string(T.Group));
T.Group(strcmpi(T.Group, "FND")) = "FS";

if numel(unique(T.SubjectID)) ~= height(T)
    error('Duplicate SubjectID values were found.');
end

pliData = T{:, cellstr([metrics, aggregateMetric])};
if any(~isfinite(pliData), 'all')
    error('Missing or non-finite PLI values were found.');
end
if any(pliData < 0, 'all') || any(pliData > 1, 'all')
    error('PLI values outside the expected 0-to-1 range were found.');
end

groups = ["FS", "Epilepsy", "Syncope"];
expectedCounts = [25, 18, 11];
groupCounts = arrayfun(@(g) sum(strcmpi(T.Group, g)), groups);

if any(groupCounts == 0)
    error('At least one required diagnostic group is absent.');
end
if any(groupCounts ~= expectedCounts)
    warning('Expected group sizes [25 18 11], but found [%s].', ...
        num2str(groupCounts));
end

knownRows = strcmpi(T.Group, "FS") | strcmpi(T.Group, "Epilepsy") | ...
    strcmpi(T.Group, "Syncope");
if any(~knownRows)
    warning('%d row(s) with unrecognised group labels were excluded.', ...
        sum(~knownRows));
    T = T(knownRows, :);
end

fprintf('Corrected CSV validated: %s\n', inputFile);
fprintf('FS: N=%d | Epilepsy: N=%d | Syncope: N=%d\n', groupCounts);
fprintf('No raw EEG files are being used.\n\n');

%% 2. SETTINGS SHARED BY BOTH FIGURES
palette = [ ...
    0.85, 0.45, 0.25; ... % FS
    0.20, 0.60, 0.60; ... % Epilepsy
    0.25, 0.45, 0.75];    % Syncope

% Lock all six PLI plots to one scale without clipping corrected observations.
observedMaximum = max(T{:, cellstr([metrics, aggregateMetric])}, [], 'all');
yMaximum = min(1, max(0.50, ceil(observedMaximum * 10) / 10));
rng(20260923, 'twister'); % Reproducible patient-dot jitter.

% Twelve tests are generated: 6 connections x 2 FS comparisons.
% The exported table provides adjustment across all 12 tests and within each
% six-connection diagnostic contrast, so the inferential family is explicit.
numberOfTests = numel(metrics) * 2;
resultMetric = strings(numberOfTests, 1);
resultComparison = strings(numberOfTests, 1);
nFS = zeros(numberOfTests, 1);
nComparator = zeros(numberOfTests, 1);
medianFS = nan(numberOfTests, 1);
q1FS = nan(numberOfTests, 1);
q3FS = nan(numberOfTests, 1);
medianComparator = nan(numberOfTests, 1);
q1Comparator = nan(numberOfTests, 1);
q3Comparator = nan(numberOfTests, 1);
medianDifference = nan(numberOfTests, 1);
cliffsDeltaValue = nan(numberOfTests, 1);
rawP = nan(numberOfTests, 1);
resultRow = 0;

%% 3. FIGURES AND MANN-WHITNEY TESTS
for iMetric = 1:numel(metrics)
    metric = metrics(iMetric);
    values = T.(metric);

    fig = figure('Color', 'w', 'Position', [100, 100, 680, 540]);
    ax = axes(fig);
    hold(ax, 'on');

    for iGroup = 1:numel(groups)
        groupIndex = strcmpi(T.Group, groups(iGroup));
        groupValues = values(groupIndex);

        boxchart(ax, repmat(iGroup, size(groupValues)), groupValues, ...
            'BoxFaceColor', palette(iGroup, :), ...
            'MarkerStyle', 'none');

        jitter = (rand(size(groupValues)) - 0.5) .* 0.18;
        scatter(ax, iGroup + jitter, groupValues, 42, ...
            palette(iGroup, :), 'filled', ...
            'MarkerEdgeColor', [0.25, 0.25, 0.25], ...
            'MarkerFaceAlpha', 0.75);
    end

    grid(ax, 'on');
    box(ax, 'off');
    set(ax, ...
        'GridColor', [0.92, 0.92, 0.92], ...
        'GridAlpha', 1, ...
        'Layer', 'bottom', ...
        'TickDir', 'out', ...
        'LineWidth', 1.1, ...
        'FontSize', 11, ...
        'XTick', 1:numel(groups), ...
        'XTickLabel', cellstr(groups));
    xlim(ax, [0.5, 3.5]);
    ylim(ax, [0, yMaximum]);
    xlabel(ax, 'Diagnostic cohort', 'FontWeight', 'bold');
    ylabel(ax, 'Phase Lag Index (PLI)', 'FontWeight', 'bold');
    title(ax, metricLabels(iMetric), 'FontWeight', 'bold');
    subtitle(ax, 'Corrected eyes-closed analysis | Standardised 20-second segments');
    hold(ax, 'off');

    figureName = metric + "_Corrected20s_Boxplot.png";
    exportgraphics(fig, fullfile(outputFolder, char(figureName)), ...
        'Resolution', 300);
    close(fig);

    fsValues = values(strcmpi(T.Group, "FS"));
    comparators = ["Epilepsy", "Syncope"];

    for iComparison = 1:numel(comparators)
        comparatorValues = values(strcmpi(T.Group, comparators(iComparison)));
        resultRow = resultRow + 1;

        resultMetric(resultRow) = metric;
        resultComparison(resultRow) = "FS vs " + comparators(iComparison);
        nFS(resultRow) = numel(fsValues);
        nComparator(resultRow) = numel(comparatorValues);
        medianFS(resultRow) = median(fsValues, 'omitnan');
        q1FS(resultRow) = prctile(fsValues, 25);
        q3FS(resultRow) = prctile(fsValues, 75);
        medianComparator(resultRow) = median(comparatorValues, 'omitnan');
        q1Comparator(resultRow) = prctile(comparatorValues, 25);
        q3Comparator(resultRow) = prctile(comparatorValues, 75);
        medianDifference(resultRow) = ...
            medianFS(resultRow) - medianComparator(resultRow);
        cliffsDeltaValue(resultRow) = cliffsDelta(fsValues, comparatorValues);
        rawP(resultRow) = ranksum(fsValues, comparatorValues, ...
            'tail', 'both');
    end
end

%% 4. AGGREGATED SENSORIMOTOR-rTPJ FIGURE
% PLI_Global_SM_rTPJ is the participant-level arithmetic mean of the six
% pathway values plotted above. It is visualised as a network summary but is
% not added to the six-pathway multiple-testing family below.
aggregateValues = T.(aggregateMetric);

fig = figure('Color', 'w', 'Position', [100, 100, 680, 540]);
ax = axes(fig);
hold(ax, 'on');

for iGroup = 1:numel(groups)
    groupIndex = strcmpi(T.Group, groups(iGroup));
    groupValues = aggregateValues(groupIndex);

    boxchart(ax, repmat(iGroup, size(groupValues)), groupValues, ...
        'BoxFaceColor', palette(iGroup, :), ...
        'MarkerStyle', 'none');

    jitter = (rand(size(groupValues)) - 0.5) .* 0.18;
    scatter(ax, iGroup + jitter, groupValues, 42, ...
        palette(iGroup, :), 'filled', ...
        'MarkerEdgeColor', [0.25, 0.25, 0.25], ...
        'MarkerFaceAlpha', 0.75);
end

grid(ax, 'on');
box(ax, 'off');
set(ax, ...
    'GridColor', [0.92, 0.92, 0.92], ...
    'GridAlpha', 1, ...
    'Layer', 'bottom', ...
    'TickDir', 'out', ...
    'LineWidth', 1.1, ...
    'FontSize', 11, ...
    'XTick', 1:numel(groups), ...
    'XTickLabel', cellstr(groups));
xlim(ax, [0.5, 3.5]);
ylim(ax, [0, 0.7]);
yticks(ax, 0:0.1:0.7);
xlabel(ax, 'Diagnostic cohort', 'FontWeight', 'bold');
ylabel(ax, 'Phase Lag Index (PLI)', 'FontWeight', 'bold');
title(ax, 'Sensorimotor-rTPJ connectivity: aggregated mean', ...
    'FontWeight', 'bold');
subtitle(ax, ...
    'Corrected eyes-closed analysis | Standardised 20-second segments');
hold(ax, 'off');

aggregateFigureName = ...
    'PLI_Global_SM_rTPJ_Corrected20s_Boxplot.png';
exportgraphics(fig, fullfile(outputFolder, aggregateFigureName), ...
    'Resolution', 300);
close(fig);

%% 5. MULTIPLE-COMPARISON ADJUSTMENT AND EXPORT
% Global family: all 12 pairwise tests.
holmPAll12 = holmAdjustment(rawP);
bonferroniPAll12 = min(rawP .* numberOfTests, 1);

% Contrast-specific families: six connections within FS-vs-epilepsy and six
% connections within FS-vs-syncope.
holmPWithinContrast6 = nan(size(rawP));
bonferroniPWithinContrast6 = nan(size(rawP));
comparisons = unique(resultComparison, 'stable');
for iComparison = 1:numel(comparisons)
    comparisonIndex = resultComparison == comparisons(iComparison);
    holmPWithinContrast6(comparisonIndex) = ...
        holmAdjustment(rawP(comparisonIndex));
    bonferroniPWithinContrast6(comparisonIndex) = ...
        min(rawP(comparisonIndex) .* sum(comparisonIndex), 1);
end

results = table( ...
    resultMetric, resultComparison, nFS, nComparator, ...
    medianFS, q1FS, q3FS, ...
    medianComparator, q1Comparator, q3Comparator, ...
    medianDifference, cliffsDeltaValue, rawP, ...
    holmPWithinContrast6, bonferroniPWithinContrast6, ...
    holmPAll12, bonferroniPAll12, ...
    'VariableNames', { ...
        'Metric', 'Comparison', 'N_FS', 'N_Comparator', ...
        'Median_FS', 'Q1_FS', 'Q3_FS', ...
        'Median_Comparator', 'Q1_Comparator', 'Q3_Comparator', ...
        'MedianDifference_FS_minus_Comparator', 'CliffsDelta', 'P_Raw', ...
        'P_Holm_WithinContrast6', 'P_Bonferroni_WithinContrast6', ...
        'P_Holm_All12', 'P_Bonferroni_All12'});

results.Significant_Raw_0_05 = results.P_Raw < 0.05;
results.Significant_Holm_WithinContrast6_0_05 = ...
    results.P_Holm_WithinContrast6 < 0.05;
results.Significant_Holm_All12_0_05 = results.P_Holm_All12 < 0.05;

resultsFile = fullfile(outputFolder, ...
    'Sensorimotor_rTPJ_IndividualConnectionStats_EyesClosed_Corrected20s.csv');
writetable(results, resultsFile);

disp(results);
fprintf(['\nFinished. Six pathway figures, one aggregated figure, and ' ...
    'the statistical table are in:\n%s\n'], ...
    outputFolder);

%% LOCAL FUNCTIONS
function [inputFile, outputFolder] = locateCorrectedCSV(outputFolderName)
    scriptFolder = fileparts(mfilename('fullpath'));
    csvName = 'BiomarkerSummaryTable_EyesClosed_Corrected20s.csv';
    candidates = {fullfile(scriptFolder, csvName), fullfile(pwd, csvName)};

    inputFile = '';
    for iCandidate = 1:numel(candidates)
        if isfile(candidates{iCandidate})
            inputFile = candidates{iCandidate};
            break;
        end
    end

    if isempty(inputFile)
        [selectedFile, selectedFolder] = uigetfile( ...
            {'*.csv', 'CSV files (*.csv)'}, ...
            'Select BiomarkerSummaryTable_EyesClosed_Corrected20s.csv');
        if isequal(selectedFile, 0)
            error('No corrected biomarker CSV was selected.');
        end
        inputFile = fullfile(selectedFolder, selectedFile);
    end

    inputFolder = fileparts(inputFile);
    outputFolder = fullfile(inputFolder, outputFolderName);
    if ~exist(outputFolder, 'dir')
        mkdir(outputFolder);
    end
end

function adjustedP = holmAdjustment(rawP)
    [sortedP, order] = sort(rawP);
    m = numel(rawP);
    sortedAdjusted = (m - (1:m)' + 1) .* sortedP;
    sortedAdjusted = cummax(sortedAdjusted);
    sortedAdjusted = min(sortedAdjusted, 1);
    adjustedP = nan(size(rawP));
    adjustedP(order) = sortedAdjusted;
end

function delta = cliffsDelta(x, y)
    % Positive delta means values tend to be higher in FS.
    pairwiseSigns = sign(x(:) - y(:)');
    delta = mean(pairwiseSigns, 'all');
end

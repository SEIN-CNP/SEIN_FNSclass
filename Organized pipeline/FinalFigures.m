%% FinalFigures.m
% Supplementary Figures S2 and S3 from participant-level tables.

clearvars
close all
clc
rng(20261113, 'twister');

scriptFolder = fileparts(mfilename('fullpath'));
if isempty(scriptFolder)
    scriptFolder = pwd;
end

masterFile = findInput(scriptFolder, ...
    "BiomarkerSummaryTable_EyesClosed_Corrected20s_ExpandedElectrodes", ...
    'Select the expanded eyes-closed biomarker table');
psiFile = findInput(scriptFolder, ...
    "PSI_P10C4_P10P9_EyesClosed", ...
    'Select the participant-level PSI table');

T = readtable(masterFile, 'VariableNamingRule', 'preserve');
PSI = readtable(psiFile, 'VariableNamingRule', 'preserve');

alphaElectrodes = ["P10", "T8", "P8", "P4"];
alphaColumns = "RelAlpha_" + alphaElectrodes;
pliColumns = ["PLI_C4_P10", "PLI_P10_P9"];
pairLabels = ["P10-C4", "P10-P9"];

requireColumns(T, ["SubjectID", "Group", alphaColumns, pliColumns], 'Biomarker');
requireColumns(PSI, "SubjectID", 'PSI');

T.SubjectID = strtrim(string(T.SubjectID));
PSI.SubjectID = strtrim(string(PSI.SubjectID));
T = T(startsWith(T.SubjectID, "sub-", 'IgnoreCase', true), :);
PSI = PSI(startsWith(PSI.SubjectID, "sub-", 'IgnoreCase', true), :);

if isempty(T)
    error('The biomarker table contains no participant rows with sub- IDs.');
end
if numel(unique(T.SubjectID)) ~= height(T) || ...
        numel(unique(PSI.SubjectID)) ~= height(PSI)
    error('Duplicate SubjectID values found in the biomarker or PSI table.');
end

group = upper(strtrim(string(T.Group)));
group(ismember(group, ["FND", "FDS"])) = "FS";
groupLabels = ["FS", "Epilepsy", "Syncope"];
[knownGroup, groupIndex] = ismember(group, upper(groupLabels));

if any(~knownGroup) || numel(unique(groupIndex)) ~= numel(groupLabels)
    error('The biomarker table must contain FS, Epilepsy, and Syncope groups.');
end

[matched, psiRow] = ismember(T.SubjectID, PSI.SubjectID);
if any(~matched)
    error('The PSI table has no matching row for: %s', ...
        char(strjoin(T.SubjectID(~matched), ", ")));
end
PSI = PSI(psiRow, :);

% PSI is directional. Keep the P10-first column names for both pairs.
psiC4 = readPSI(PSI, ["PSI_P10_C4", "PSI_P10C4"]);
psiP9 = readPSI(PSI, ["PSI_P10_P9", "PSI_P10P9"]);
psiValues = [psiC4, psiP9];

alpha = zeros(height(T), numel(alphaColumns));
for k = 1:numel(alphaColumns)
    alpha(:, k) = 100 * numericColumn(T, alphaColumns(k));
end

pli = zeros(height(T), numel(pliColumns));
for k = 1:numel(pliColumns)
    pli(:, k) = numericColumn(T, pliColumns(k));
end

pliLimits = [0 0.7];
if any(pli(:) < pliLimits(1) | pli(:) > pliLimits(2))
    error('Some PLI values fall outside the shared plot limits of 0 to 0.7.');
end

outFolder = fullfile(scriptFolder, 'Focused_Figures_Output');
if ~isfolder(outFolder)
    mkdir(outFolder);
end

%% S2. Relative alpha power
figAlpha = figure('Color', 'w', 'Position', [80 80 1100 850]);
layoutAlpha = tiledlayout(figAlpha, 2, 2, ...
    'TileSpacing', 'compact', 'Padding', 'compact');
title(layoutAlpha, 'Relative alpha power variability', 'FontWeight', 'bold');

alphaUpper = max(50, 5 * ceil(max(alpha(:)) / 5));
markers = {'o', 's', 'd'};
fills = {[1 1 1], [0.65 0.65 0.65], [0.12 0.12 0.12]};

for k = 1:numel(alphaElectrodes)
    ax = nexttile(layoutAlpha);
    drawBoxes(ax, groupIndex, alpha(:, k));
    hold(ax, 'on');

    for g = 1:numel(groupLabels)
        mask = groupIndex == g;
        x = g + 0.20 * (rand(nnz(mask), 1) - 0.5);
        scatter(ax, x, alpha(mask, k), 30, markers{g}, ...
            'MarkerEdgeColor', 'k', 'MarkerFaceColor', fills{g});
    end

    hold(ax, 'off');
    stylePanel(ax, groupLabels, alphaElectrodes(k), ...
        'Relative alpha power (%)', [0 alphaUpper]);
end

saveFigurePair(figAlpha, outFolder, 'RelativeAlpha_rTPJ_2x2');

%% S3. PLI with PSI sign
figPLI = figure('Color', 'w', 'Position', [80 80 1180 520]);
layoutPLI = tiledlayout(figPLI, 1, 2, ...
    'TileSpacing', 'compact', 'Padding', 'compact');
title(layoutPLI, 'Phase Lag Index variability with Phase Slope Index sign', ...
    'FontWeight', 'bold');
subtitle(layoutPLI, ...
    'Filled marker: PSI > 0     Hollow marker: PSI < 0     x marker: PSI = 0');

for k = 1:numel(pairLabels)
    ax = nexttile(layoutPLI);
    drawBoxes(ax, groupIndex, pli(:, k));
    hold(ax, 'on');

    for g = 1:numel(groupLabels)
        mask = groupIndex == g;
        x = g + 0.20 * (rand(nnz(mask), 1) - 0.5);
        y = pli(mask, k);
        signs = psiValues(mask, k);
        positive = signs > 0;
        negative = signs < 0;
        zero = signs == 0;

        scatter(ax, x(positive), y(positive), 46, 'o', ...
            'MarkerEdgeColor', 'k', 'MarkerFaceColor', [0.12 0.12 0.12]);
        scatter(ax, x(negative), y(negative), 46, 'o', ...
            'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'none');
        scatter(ax, x(zero), y(zero), 46, 'x', 'MarkerEdgeColor', 'k');
    end

    hold(ax, 'off');
    stylePanel(ax, groupLabels, pairLabels(k), 'Phase Lag Index', pliLimits);
    yticks(ax, 0:0.1:0.7);
end

saveFigurePair(figPLI, outFolder, 'PLI_with_PSI_P10C4_P10P9');
fprintf('\nFigures saved in %s\n', outFolder);

%% Local functions

function path = findInput(folder, stem, prompt)
    for ext = [".xlsx", ".csv"]
        candidate = fullfile(folder, stem + ext);
        if isfile(candidate)
            path = candidate;
            return
        end
    end

    [file, location] = uigetfile( ...
        {'*.xlsx;*.csv', 'Excel and CSV files (*.xlsx, *.csv)'}, prompt, folder);
    if isequal(file, 0)
        error('File selection cancelled for %s.', char(stem));
    end
    path = fullfile(location, file);
end

function requireColumns(T, columns, label)
    missing = setdiff(columns, string(T.Properties.VariableNames));
    if ~isempty(missing)
        error('%s table is missing: %s', label, char(strjoin(missing, ', ')));
    end
end

function values = numericColumn(T, name)
    values = T.(name);
    if isnumeric(values)
        values = double(values);
    else
        values = str2double(string(values));
    end
    if any(~isfinite(values))
        error('Missing or nonnumeric values in %s.', char(name));
    end
end

function values = readPSI(T, candidates)
    available = candidates(ismember(candidates, string(T.Properties.VariableNames)));
    if isempty(available)
        error('PSI table is missing %s.', char(strjoin(candidates, ' or ')));
    end
    values = numericColumn(T, available(1));
end

function drawBoxes(ax, groupIndex, values)
    boxes = boxchart(ax, groupIndex, values, 'MarkerStyle', 'none');
    boxes.BoxFaceColor = [0.87 0.87 0.87];
    boxes.LineWidth = 1.05;
end

function stylePanel(ax, groupLabels, panelTitle, yLabel, yLimits)
    set(ax, 'XTick', 1:numel(groupLabels), ...
        'XTickLabel', cellstr(groupLabels), ...
        'XLim', [0.5 numel(groupLabels) + 0.5], ...
        'YLim', yLimits, 'FontSize', 10, 'Box', 'off');
    title(ax, panelTitle, 'FontWeight', 'bold');
    ylabel(ax, yLabel);
    grid(ax, 'on');
    ax.GridAlpha = 0.15;
end

function saveFigurePair(fig, folder, stem)
    exportgraphics(fig, fullfile(folder, [stem '.png']), 'Resolution', 300);
    exportgraphics(fig, fullfile(folder, [stem '.pdf']), 'ContentType', 'vector');
end
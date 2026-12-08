%% diagFND13_PLI_Variability_ExpandedEC_BHFDR
% Exploratory between-participant variability in eyes-closed PLI.
% 4 interhemispheric + 12 individual sensorimotor-rTPJ connections.
% Primary inference: two-sided raw-label permutation test of IQR difference,
% BH-FDR across all 32 tests (16 connections x 2 comparisons).
% Descriptive only: MAD. Percentile bootstrap CIs describe uncertainty and
% are NOT necessarily consistent with raw-label permutation p-values.
% Important: permuting raw observations tests exchangeability (identical
% group distributions), not equality of IQR alone when distributions differ.
% No mean network/aggregate connectivity. No EEG re-extraction.

clear; clc; close all;
rng(20260923, 'twister');

%% SETTINGS
expectedFileName = 'BiomarkerSummaryTable_EyesClosed_Corrected20s_ExpandedElectrodes.xlsx';
numberOfPermutations = 10000;
numberOfResamples = 50000;
alphaLevel = 0.05;
condition = "Eyes Closed";
groups = ["FS", "Epilepsy", "Syncope"];
comparisonPairs = ["FS", "Epilepsy"; "FS", "Syncope"];

interhemispheric = ["PLI_P10_P9", "PLI_T8_T7", "PLI_P8_P7", "PLI_P4_P3"];
sensorimotor = ["PLI_C3_P10", "PLI_C3_T8", "PLI_C3_P8", "PLI_C3_P4", ...
                "PLI_Cz_P10", "PLI_Cz_T8", "PLI_Cz_P8", "PLI_Cz_P4", ...
                "PLI_C4_P10", "PLI_C4_T8", "PLI_C4_P8", "PLI_C4_P4"];
pliVariables = [interhemispheric, sensorimotor];
measureFamilies = [repmat("Interhemispheric", 1, numel(interhemispheric)), ...
    repmat("Sensorimotor-rTPJ", 1, numel(sensorimotor))];
pliLabels = replace(erase(pliVariables, "PLI_"), "_", "-");

scriptFolder = fileparts(mfilename('fullpath'));
if isempty(scriptFolder), scriptFolder = pwd; end
inputFile = locateInputFile(scriptFolder, expectedFileName);
outputFolder = fullfile(scriptFolder, 'PLI_Variability_ExpandedEC_BHFDR_Output');
if ~isfolder(outputFolder), mkdir(outputFolder); end

T = readAndValidate(inputFile, pliVariables);
Descriptors = table();
Differences = table();
SubjectValues = table();

%% GROUP DESCRIPTORS AND COMPARISONS
for iMeasure = 1:numel(pliVariables)
    variable = pliVariables(iMeasure);
    label = pliLabels(iMeasure);
    family = measureFamilies(iMeasure);
    allValues = T.(variable);

    subjectRows = table(repmat(condition,height(T),1), T.SubjectID, T.Group, ...
        repmat(family,height(T),1), repmat(label,height(T),1), allValues, ...
        'VariableNames', {'Condition','SubjectID','Group','MeasureFamily','Measure','PLI'});
    SubjectValues = [SubjectValues; subjectRows]; %#ok<AGROW>

    for group = groups
        values = allValues(T.Group == group);
        med = median(values);
        q1 = prctile(values,25);
        q3 = prctile(values,75);
        madValue = median(abs(values-med));
        newRow = table(condition, family, label, group, numel(values), ...
            med,q1,q3,q3-q1,madValue,mean(values),std(values,0), ...
            'VariableNames', {'Condition','MeasureFamily','Measure','Group','N', ...
            'Median','Q1','Q3','IQR','MAD','Mean','SD'});
        Descriptors = [Descriptors; newRow]; %#ok<AGROW>
    end

    for iComparison = 1:size(comparisonPairs,1)
        group1 = comparisonPairs(iComparison,1);
        group2 = comparisonPairs(iComparison,2);
        v1 = allValues(T.Group == group1);
        v2 = allValues(T.Group == group2);
        [deltaIQR, pIQR, ci, deltaMAD] = compareIQR( ...
            v1,v2,numberOfPermutations,numberOfResamples);
        newRow = table(condition, family, label, group1+" - "+group2, ...
            numel(v1),numel(v2),deltaIQR,ci(1),ci(2),pIQR,deltaMAD, ...
            numberOfPermutations,numberOfResamples, ...
            'VariableNames', {'Condition','MeasureFamily','Measure','Comparison', ...
            'N_Group1','N_Group2','DifferenceInIQR','IQR_CI_Lower','IQR_CI_Upper', ...
            'IQR_PermutationP','DifferenceInMAD_Descriptive','NumberOfPermutations', ...
            'NumberOfResamples'});
        Differences = [Differences; newRow]; %#ok<AGROW>
    end
    fprintf('Completed %2d/%2d: %s\n',iMeasure,numel(pliVariables),label);
end

%% ONE BH-FDR FAMILY ACROSS ALL 32 PRIMARY IQR TESTS
Differences.IQR_P_BHFDR = benjaminiHochberg(Differences.IQR_PermutationP);
Differences.IQR_Significant_BHFDR = Differences.IQR_P_BHFDR <= alphaLevel;
Differences.TestsInFDRFamily = repmat(height(Differences),height(Differences),1);
assert(height(Differences)==32, 'Expected 32 tests (16 pathways x 2 comparisons).');

Summary = Differences(:, {'MeasureFamily','Measure','Comparison', ...
    'N_Group1','N_Group2','DifferenceInIQR','IQR_CI_Lower','IQR_CI_Upper', ...
    'IQR_PermutationP','IQR_P_BHFDR','IQR_Significant_BHFDR'});
Summary = sortrows(Summary,'IQR_P_BHFDR','ascend');

%% FOUR-BY-FOUR DISTRIBUTION FIGURE, SHARED Y-AXIS
fig = figure('Color','w','Position',[40 30 1550 1250]);
layout = tiledlayout(fig,4,4,'TileSpacing','compact','Padding','compact');
title(layout, sprintf('Eyes-closed PLI variability | FS n=%d | Epilepsy n=%d | Syncope n=%d', ...
    sum(T.Group=="FS"), sum(T.Group=="Epilepsy"), sum(T.Group=="Syncope")), ...
    'FontSize',15,'FontWeight','bold');
allPli = T{:, cellstr(pliVariables)};
yMax = min(1,ceil((max(allPli(:))*1.08)/0.05)*0.05);
if yMax <= 0, yMax = 0.1; end
for k = 1:numel(pliVariables)
    ax = nexttile(layout,k);
    g = categorical(T.Group,cellstr(groups),'Ordinal',true);
    v = T.(pliVariables(k));
    boxchart(ax,g,v,'MarkerStyle','none','BoxFaceColor',[0.32 0.56 0.79]);
    hold(ax,'on');
    swarmchart(ax,g,v,15,[0.15 0.15 0.15],'filled', ...
        'MarkerFaceAlpha',0.55,'XJitterWidth',0.22);
    hold(ax,'off');
    title(ax,char(pliLabels(k)),'FontWeight','bold');
    ylabel(ax,'PLI');
    ylim(ax,[0 yMax]);
    grid(ax,'on');
    ax.FontSize = 9;
end
exportgraphics(fig,fullfile(outputFolder,'PLI_Variability_16Connections.png'), ...
    'Resolution',250);
close(fig);

%% EXPORT: MULTI-SHEET XLSX AND EASY-TO-OPEN CSVs
workbook = fullfile(outputFolder,'PLI_Variability_ExpandedEC_BHFDR.xlsx');
writetable(Summary,workbook,'Sheet','Summary');
writetable(Descriptors,workbook,'Sheet','Descriptors');
writetable(Differences,workbook,'Sheet','AllTests');
writetable(SubjectValues,workbook,'Sheet','SubjectValues');
writetable(Summary,fullfile(outputFolder,'PLI_Variability_Summary_BHFDR.csv'));
writetable(Descriptors,fullfile(outputFolder,'PLI_Variability_Descriptors.csv'));

fprintf('\nPLI variability complete: 16 pathways, 32 planned tests.\n');
fprintf('BH-FDR q=%.3f; significant tests: %d/32.\n', ...
    alphaLevel,sum(Differences.IQR_Significant_BHFDR));
disp(Summary);
fprintf('Saved to: %s\n',outputFolder);

%% LOCAL FUNCTIONS
function file = locateInputFile(folder,expectedName)
    candidates = {fullfile(folder,expectedName), fullfile(pwd,expectedName)};
    file = '';
    for k = 1:numel(candidates)
        if isfile(candidates{k}), file = candidates{k}; return; end
    end
    [name,where] = uigetfile({'*.xlsx;*.csv','Excel or CSV (*.xlsx, *.csv)'}, ...
        'Select corrected 20s expanded-electrodes eyes-closed master table');
    if isequal(name,0), error('No master table selected.'); end
    file = fullfile(where,name);
end

function T = readAndValidate(file,variables)
    T = readtable(file,'TextType','string','VariableNamingRule','preserve');
    required = ["SubjectID","Group",variables];
    missing = setdiff(required,string(T.Properties.VariableNames));
    if ~isempty(missing)
        error('Master table is missing required columns: %s',strjoin(missing,', '));
    end
    T.SubjectID = strtrim(string(T.SubjectID));
    T.Group = strtrim(string(T.Group));
    T.Group(T.Group=="FND") = "FS";
    if any(~ismember(T.Group,["FS","Epilepsy","Syncope"]))
        error('Unexpected diagnostic group(s) in master table.');
    end
    if any(ismissing(T.SubjectID)) || any(strlength(T.SubjectID)==0) || ...
            numel(unique(T.SubjectID))~=height(T)
        error('Missing or duplicate subject IDs.');
    end
    for variable = variables
        if ~isnumeric(T.(variable))
            T.(variable) = str2double(string(T.(variable)));
        end
    end
    values = T{:,cellstr(variables)};
    if any(~isfinite(values(:))) || any(values(:)<0) || any(values(:)>1)
        error('PLI values must be finite numbers between 0 and 1; check master table.');
    end
    counts = [sum(T.Group=="FS"),sum(T.Group=="Epilepsy"),sum(T.Group=="Syncope")];
    fprintf('Group counts: FS=%d, epilepsy=%d, syncope=%d\n',counts);
    if any(counts~=[25,18,11])
        warning('Expected counts [25 18 11], observed [%s]. Verify QC.',num2str(counts));
    end
end

function [deltaIQR,p,ci,deltaMAD] = compareIQR(x,y,nPerm,nBoot)
    x = x(:); y = y(:);
    deltaIQR = iqr(x)-iqr(y);
    deltaMAD = median(abs(x-median(x))) - median(abs(y-median(y)));
    pooled = [x;y]; nx = numel(x); n = numel(pooled);
    extreme = 0;
    for k = 1:nPerm
        ix = randperm(n);
        a = pooled(ix(1:nx));
        b = pooled(ix(nx+1:end));
        d = iqr(a)-iqr(b);
        if abs(d)>=abs(deltaIQR), extreme = extreme+1; end
    end
    p = (extreme+1)/(nPerm+1);
    bx = x(randi(numel(x),numel(x),nBoot));
    by = y(randi(numel(y),numel(y),nBoot));
    bootDelta = (prctile(bx,75,1)-prctile(bx,25,1)) - ...
        (prctile(by,75,1)-prctile(by,25,1));
    ci = prctile(bootDelta,[2.5 97.5]);
end

function q = benjaminiHochberg(p)
    p = p(:);
    if any(~isfinite(p)) || any(p<0) || any(p>1)
        error('Invalid p-values for BH-FDR.');
    end
    [sortedP,order] = sort(p);
    m = numel(p);
    ranked = sortedP.*m./(1:m)';
    ranked = flipud(cummin(flipud(ranked)));
    q = zeros(m,1);
    q(order) = min(1,ranked);
end

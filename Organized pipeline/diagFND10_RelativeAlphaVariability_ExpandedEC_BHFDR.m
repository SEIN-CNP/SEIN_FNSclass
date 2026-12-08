%% diagFND10_RelativeAlphaVariability_ExpandedEC_BHFDR
% Expanded eyes-closed relative alpha variability analysis.
% Based on the prior diagFND10 script: IQR/MAD, permutation tests,
% bootstrap CIs, Brown-Forsythe sensitivity check, and distribution plots.
% FOUR INDIVIDUAL ELECTRODES ONLY: P10, T8, P8, P4. NO rTPJ mean.
% Primary multiple comparison correction: BH-FDR on 8 IQR p-values
% (4 electrodes x FS-vs-Epilepsy/FS-vs-Syncope). Exploratory analysis.
% No raw EEG is loaded or reprocessed by this script.
clearvars; clc; close all;

%% SETTINGS
expectedFileName = 'BiomarkerSummaryTable_EyesClosed_Corrected20s_ExpandedElectrodes.xlsx';
measureVariables = ["RelAlpha_P10", "RelAlpha_T8", "RelAlpha_P8", "RelAlpha_P4"];
measureLabels    = ["P10", "T8", "P8", "P4"];
groups = ["FS", "Epilepsy", "Syncope"];
comparisonPairs = ["FS", "Epilepsy"; "FS", "Syncope"];
fdrLevel = 0.05;
numberOfResamples = 50000;
numberOfPermutations = 10000;
rng(20260923, 'twister');

scriptFolder = fileparts(mfilename('fullpath'));
if isempty(scriptFolder); scriptFolder = pwd; end

%% FIND INPUT (XLSX MASTER TABLE)
% Prefer the script's folder or its parent; otherwise choose interactively.
candidates = {fullfile(scriptFolder, expectedFileName), ...
              fullfile(pwd, expectedFileName)};
inputFile = '';
for k = 1:numel(candidates)
    if isfile(candidates{k}); inputFile = candidates{k}; break; end
end
if isempty(inputFile)
    [fileName, folder] = uigetfile({'*.xlsx;*.csv','Biomarker table (*.xlsx, *.csv)'}, ...
        'Select expanded eyes-closed biomarker master table');
    if isequal(fileName,0); error('No input table selected.'); end
    inputFile = fullfile(folder, fileName);
end
outputFolder = fullfile(fileparts(inputFile), 'RelativeAlpha_Variability_ExpandedEC_BHFDR');
if ~isfolder(outputFolder); mkdir(outputFolder); end
fprintf('Reading: %s\n', inputFile);

%% LOAD AND VALIDATE
T = readtable(inputFile, 'TextType', 'string', 'VariableNamingRule', 'preserve');
required = ["SubjectID", "Group", measureVariables];
missingColumns = setdiff(required, string(T.Properties.VariableNames));
if ~isempty(missingColumns)
    error('Missing required master-table columns: %s', strjoin(missingColumns, ', '));
end
T.SubjectID = strtrim(string(T.SubjectID));
T.Group = strtrim(string(T.Group));
T.Group(strcmpi(T.Group,"FND")) = "FS";
if any(~startsWith(T.SubjectID,"sub-",'IgnoreCase',true))
    error('Unexpected SubjectID format. Check source table.');
end
if any(~ismember(T.Group,groups))
    error('Unknown diagnostic group in input table.');
end
if numel(unique(T.SubjectID)) ~= height(T)
    error('Duplicate SubjectIDs found in input table.');
end
for variable = measureVariables
    if ~isnumeric(T.(variable))
        T.(variable) = str2double(string(T.(variable)));
    end
    x = T.(variable);
    if any(~isfinite(x)) || any(x<0 | x>1)
        error('%s contains missing, nonfinite or out-of-range relative-alpha values.',variable);
    end
end
counts = arrayfun(@(g)sum(T.Group==g),groups);
fprintf('Eyes closed: FS=%d, Epilepsy=%d, Syncope=%d.\n',counts);
if any(counts < 5)
    error('One or more groups have fewer than 5 subjects; review the dataset.');
end
if any(counts ~= [25 18 11])
    warning('Cohort sizes differ from prior expanded master table [25 18 11]. Review QC.');
end

%% DESCRIPTIVE STATISTICS / INDIVIDUAL GROUP COMPARISONS
Descriptors = table();
Differences = table();
SubjectValues = table();
allX = T{:,cellstr(measureVariables)};
sharedYAxisMaximum = min(1, max(0.05,ceil(1.05*max(allX,[],'all')/0.05)*0.05));
for iMeasure = 1:numel(measureVariables)
    measure = measureLabels(iMeasure);
    x = T.(measureVariables(iMeasure));
    subjectRows = table(T.SubjectID,T.Group,repmat(measure,height(T),1),x, ...
        'VariableNames',{'SubjectID','Group','Measure','RelativeAlphaPower'});
    SubjectValues = [SubjectValues;subjectRows]; %#ok<AGROW>

    for g = groups
        v = x(T.Group==g);
        med = median(v);
        q1 = prctile(v,25);
        q3 = prctile(v,75);
        madValue = median(abs(v-med)); % unscaled MAD
        cv = 100*std(v,0)/abs(mean(v));
        d = table(measure,g,numel(v),med,q1,q3,q3-q1,madValue, ...
            mean(v),std(v,0),var(v,0),cv, ...
            'VariableNames',{'Measure','Group','N','Median','Q1','Q3', ...
            'IQR','MAD','Mean','SD','Variance','CV_Percent'});
        Descriptors = [Descriptors;d]; %#ok<AGROW>
    end

    for j = 1:size(comparisonPairs,1)
        g1 = comparisonPairs(j,1);
        g2 = comparisonPairs(j,2);
        x1 = x(T.Group==g1);
        x2 = x(T.Group==g2);
        [dIQR,dMAD,pIQR,pMAD,ciIQR,ciMAD] = variabilityDifference( ...
            x1,x2,numberOfPermutations,numberOfResamples);
        pooled = [x1;x2];
        membership = [repmat(g1,numel(x1),1);repmat(g2,numel(x2),1)];
        pBF = vartestn(pooled,cellstr(membership), ...
            'TestType','BrownForsythe','Display','off');
        ciIQRText = string(sprintf('%+.6f to %+.6f',ciIQR(1),ciIQR(2)));
        ciMADText = string(sprintf('%+.6f to %+.6f',ciMAD(1),ciMAD(2)));
        comparison = g1+" vs "+g2;
        d = table(measure,comparison,numel(x1),numel(x2),dIQR, ...
            ciIQR(1),ciIQR(2),ciIQRText,pIQR,dMAD, ...
            ciMAD(1),ciMAD(2),ciMADText,pMAD,pBF, ...
            'VariableNames',{'Measure','Comparison','N_Group1','N_Group2', ...
            'DifferenceInIQR','IQR_CI_Lower','IQR_CI_Upper','IQR_95CI', ...
            'IQR_PermutationP','DifferenceInMAD','MAD_CI_Lower','MAD_CI_Upper', ...
            'MAD_95CI','MAD_PermutationP','BrownForsytheP'});
        Differences = [Differences;d]; %#ok<AGROW>
    end
    createDistributionFigure(T.Group,x,measure,sharedYAxisMaximum,outputFolder);
end

%% PRIMARY BH-FDR CORRECTION ACROSS ALL 8 IQR TESTS
% Do NOT correct separately for each electrode or comparison pair.
assert(height(Differences) == 8,'Expected exactly 8 primary IQR tests.');
Differences.IQR_P_BHFDR = bhAdjust(Differences.IQR_PermutationP);
Differences.IQR_Significant_BHFDR = Differences.IQR_P_BHFDR <= fdrLevel;
Differences.TestsInPrimaryFamily = repmat(height(Differences),height(Differences),1);
% MAD and Brown-Forsythe are sensitivity analyses, not additional primary
% discoveries; provide adjusted p-values across each respective 8-test set
% for transparency, without claiming independent confirmatory evidence.
Differences.MAD_P_BHFDR_Sensitivity = bhAdjust(Differences.MAD_PermutationP);
Differences.BrownForsythe_P_BHFDR_Sensitivity = bhAdjust(Differences.BrownForsytheP);
Differences.NumberOfResamples = repmat(numberOfResamples,height(Differences),1);
Differences.NumberOfPermutations = repmat(numberOfPermutations,height(Differences),1);

Summary = Differences(:,{'Measure','Comparison','N_Group1','N_Group2', ...
    'DifferenceInIQR','IQR_95CI','IQR_PermutationP', ...
    'IQR_P_BHFDR','IQR_Significant_BHFDR','DifferenceInMAD', ...
    'MAD_95CI','MAD_PermutationP','MAD_P_BHFDR_Sensitivity', ...
    'BrownForsytheP','BrownForsythe_P_BHFDR_Sensitivity'});

%% EXPORT EXCEL (FOR REVIEW) AND CSV (FOR AUTOMATION)
excelFile = fullfile(outputFolder,'RelativeAlpha_Variability_ExpandedEC_BHFDR.xlsx');
writetable(Summary,excelFile,'Sheet','Summary');
writetable(Descriptors,excelFile,'Sheet','Descriptors');
writetable(Differences,excelFile,'Sheet','AllTests');
writetable(SubjectValues,excelFile,'Sheet','SubjectValues');
writetable(Summary,fullfile(outputFolder,'RelativeAlpha_Variability_Summary_BHFDR.csv'));
writetable(Descriptors,fullfile(outputFolder,'RelativeAlpha_Variability_Descriptors.csv'));
fprintf('\nRelative alpha variability analysis completed.\n');
fprintf('Primary BH-FDR: 8 IQR tests, q=%.3f.\n',fdrLevel);
fprintf('Significant adjusted IQR comparisons: %d of 8.\n', ...
    nnz(Differences.IQR_Significant_BHFDR));
disp(Summary);
fprintf('Saved workbook: %s\n',excelFile);

%% LOCAL FUNCTIONS
function [differenceIQR,differenceMAD,pIQR,pMAD,iqrCI,madCI] = ...
    variabilityDifference(values1,values2,nPerm,nBoot)
    differenceIQR = iqr(values1)-iqr(values2);
    differenceMAD = median(abs(values1-median(values1))) - ...
        median(abs(values2-median(values2)));
    pooled = [values1;values2];
    n1 = numel(values1);
    nullIQR = zeros(nPerm,1);
    nullMAD = zeros(nPerm,1);
    for j = 1:nPerm
        shuffled = pooled(randperm(numel(pooled)));
        a = shuffled(1:n1); b = shuffled(n1+1:end);
        nullIQR(j) = iqr(a)-iqr(b);
        nullMAD(j) = median(abs(a-median(a))) - median(abs(b-median(b)));
    end
    % Two-sided pooled-label permutation: exact for equal-distribution null.
    % Differences in location or distribution shape can also affect this test.
    pIQR = (sum(abs(nullIQR)>=abs(differenceIQR))+1)/(nPerm+1);
    pMAD = (sum(abs(nullMAD)>=abs(differenceMAD))+1)/(nPerm+1);
    % Bootstrap within groups, then percentile CIs for dispersion differences.
    boot1 = values1(randi(numel(values1),numel(values1),nBoot));
    boot2 = values2(randi(numel(values2),numel(values2),nBoot));
    bIQR = (prctile(boot1,75,1)-prctile(boot1,25,1)) - ...
        (prctile(boot2,75,1)-prctile(boot2,25,1));
    med1 = median(boot1,1); med2 = median(boot2,1);
    bMAD = median(abs(boot1-med1),1)-median(abs(boot2-med2),1);
    iqrCI = prctile(bIQR,[2.5 97.5]);
    madCI = prctile(bMAD,[2.5 97.5]);
end

function pAdj = bhAdjust(p)
    sz = size(p);
    p = p(:);
    if any(~isfinite(p) | p<0 | p>1)
        error('Invalid planned p-value in BH-FDR family. Investigate before adjusting.');
    end
    [pSorted,order] = sort(p);
    m = numel(p);
    sortedAdj = pSorted.*m./(1:m)';
    sortedAdj = min(1,flipud(cummin(flipud(sortedAdj))));
    pAdj = zeros(m,1);
    pAdj(order) = sortedAdj;
    pAdj = reshape(pAdj,sz);
end

function createDistributionFigure(groupLabels,values,measure,yMax,outputFolder)
    fig = figure('Color','w','Position',[100 100 760 540]);
    category = categorical(groupLabels,["FS","Epilepsy","Syncope"], ...
        'Ordinal',true);
    boxchart(category,values,'MarkerStyle','none', ...
        'BoxFaceColor',[0.32 0.56 0.79]);
    hold on;
    swarmchart(category,values,35,[0.15 0.15 0.15],'filled', ...
        'MarkerFaceAlpha',0.65,'XJitterWidth',0.25);
    hold off;
    ylabel('Relative alpha power');xlabel('Diagnostic group');
    title(sprintf('Eyes closed | %s relative alpha variability',measure));
    subtitle('Individual electrodes | Corrected 20-second EEG');
    ylim([0,yMax]);
    grid on;set(gca,'FontSize',11);
    exportgraphics(fig,fullfile(outputFolder, ...
        sprintf('RelativeAlpha_EyesClosed_%s.png',char(measure))), ...
        'Resolution',300);
    close(fig);
end

%% diagFND16_PSI_Directionality_EyesClosed
% Separate exploratory directionality extraction, based on the user's
% corrected memory-safe eyes-closed EEG pipeline.
%
% Preserves: first qualifying continuous EC event >=22 s across scans;
% first 22 s; discard initial 2 s; analyse next 20 s; original 1-40 Hz
% filtering, Fp1 regression, demean and common average reference.
%
% Only P10 -> C4 and P10 -> P9 ordered pairs are evaluated. Positive PSI
% for an ordered pair means that the FIRST channel tends to lead the SECOND
% (according to FieldTrip's definition); this does not establish causality.
%
% PSI choice: 10 non-overlapping 2-s Hanning epochs, frequencies 6:0.5:14 Hz,
% PSI half-bandwidth 2 Hz, extract only the PSI at 10 Hz (alpha 8-12 Hz).
% This is EXPLORATORY and needs reliability/sign checks before inference.

clearvars;
close all;
clc;

%% 1. SETTINGS
requiredRawSeconds = 22;
discardSeconds     = 2;
analysisSeconds    = 20;
preprocessBandHz   = [1 40];
subjectSelection   = "all"; % First test ONE known participant: "[sub-Vr03]"
psiEpochSeconds    = 2;
psiFrequencyHz     = 10;
psiBandwidthHz     = 2; % half-bandwidth: 8-12 Hz around 10 Hz
frequencyGridHz    = 6:0.5:14;

%% 2. PATH SETUP

scriptPath = matlab.desktop.editor.getActiveFilename;

if isempty(scriptPath)

    error('Save this script before running it so its repository path can be determined.');

end

repoPath = fileparts(scriptPath);

matlabIndices = strfind(lower(repoPath), 'matlab');

if ~isempty(matlabIndices)

    addpath(genpath(repoPath(1:matlabIndices(1) + length('matlab') - 1)));

else

    addpath(genpath(repoPath));

end

myDataPath = diagFND_personalDataPathNEW();

if ~isfield(myDataPath, 'proj_dirinput') || ~isfolder(myDataPath.proj_dirinput)

    error('myDataPath.proj_dirinput is missing or is not an accessible folder.');

end

if ~isfield(myDataPath, 'proj_diroutput')

    error('myDataPath.proj_diroutput is not defined.');

end

if ~isfolder(myDataPath.proj_diroutput)

    mkdir(myDataPath.proj_diroutput);

end

% Find the diagnosis key without depending on MATLAB's current folder.

keyCandidates = dir(fullfile(repoPath, '**', 'patient_keys.csv'));

if isempty(keyCandidates) && isfile(fullfile(repoPath, 'patient_keys.csv'))

    keyCandidates = dir(fullfile(repoPath, 'patient_keys.csv'));

end

if isempty(keyCandidates)

    error('patient_keys.csv was not found under the repository folder: %s', repoPath);

end

keyFile = fullfile(keyCandidates(1).folder, keyCandidates(1).name);

keyTable = readtable(keyFile, 'TextType', 'string');

requiredKeyColumns = {'sub_label', 'diagnosis'};

if ~all(ismember(requiredKeyColumns, keyTable.Properties.VariableNames))

    error('patient_keys.csv must contain columns named sub_label and diagnosis.');

end

keyTable.sub_label = strtrim(erase(string(keyTable.sub_label), ["'", '"']));

keyTable.diagnosis = strtrim(erase(string(keyTable.diagnosis), ["'", '"']));

if exist('butter', 'file') ~= 2 || exist('hilbert', 'file') ~= 2

    error(['This pipeline requires butter() and hilbert() from the MATLAB ', ...
           'Signal Processing Toolbox.']);

end

if exist('ft_freqanalysis','file') ~= 2 || exist('ft_connectivityanalysis','file') ~= 2
    error('FieldTrip functions missing. Add FieldTrip to your MATLAB path first.');
end

%% 3. SUBJECT SELECTION

subjFolders = dir(fullfile(myDataPath.proj_dirinput, 'sub-*'));

subjects = string({subjFolders([subjFolders.isdir]).name})';

subjects = sort(subjects);

if isempty(subjects)

    error('No sub-* participant folders were found in %s.', myDataPath.proj_dirinput);

end

if strcmpi(strtrim(subjectSelection), "all")

    selectedSubjects = subjects;

else

    selectedSubjects = string(extractBetween(subjectSelection, '[', ']'));

    selectedSubjects = strtrim(selectedSubjects(:));

    if isempty(selectedSubjects)

        error('Use subjectSelection = "all" or a list such as "[sub-Vr03], [sub-Vr08]".');

    end

    unknownSubjects = setdiff(selectedSubjects, subjects);

    if ~isempty(unknownSubjects)

        error('Unknown participant folder(s): %s', strjoin(unknownSubjects, ', '));

    end

end

nSubjects = numel(selectedSubjects);

fprintf('\nCorrected eyes-closed run: %d subject(s) selected.\n', nSubjects);

fprintf('Rule: one continuous event >= %.1f s; analyse exactly %.1f-%.1f s.\n\n', ...
    requiredRawSeconds, discardSeconds, requiredRawSeconds);

%% 4. PREALLOCATE OUTPUT AND QC COLUMNS
subjectID = selectedSubjects;
group = strings(nSubjects,1);
status = repmat("NOT_PROCESSED",nSubjects,1);
errorMessage = strings(nSubjects,1);
selectedRecording = strings(nSubjects,1);
selectedEventIndex = nan(nSubjects,1);
eventDurationSeconds = nan(nSubjects,1);
samplingRateHz = nan(nSubjects,1);
raw22Samples = nan(nSubjects,1);
discardedSamples = nan(nSubjects,1);
analysedSamples = nan(nSubjects,1);
analysedDurationSeconds = nan(nSubjects,1);
PSI_P10_C4 = nan(nSubjects,1);
PSI_P10_P9 = nan(nSubjects,1);
numEpochs = nan(nSubjects,1);

%% 5. SERIAL EXTRACTION LOOP

for iSubject = 1:nSubjects

    currentSubject = subjectID(iSubject);

    fprintf('[%d/%d] %s\n', iSubject, nSubjects, currentSubject);

    % Diagnosis lookup is performed even when EEG processing later fails.

    keyRow = find(strcmpi(keyTable.sub_label, currentSubject), 1, 'first');

    if isempty(keyRow)

        group(iSubject) = "Unknown";

    else

        group(iSubject) = keyTable.diagnosis(keyRow);
        if strcmpi(group(iSubject), "FND")
            group(iSubject) = "FS";
        end

    end

    try

        scansFile = fullfile(myDataPath.proj_dirinput, currentSubject, 'eeg', ...
            currentSubject + "_scans.tsv");

        if ~isfile(scansFile)

            status(iSubject) = "EXCLUDED_MISSING_SCANS_TSV";

            errorMessage(iSubject) = "No subject scans TSV was found.";

            fprintf('  Excluded: missing scans TSV.\n');

            continue

        end

        scansTable = readtable(char(scansFile), ...
    'FileType', 'text', ...
    'Delimiter', '\t', ...
    'TextType', 'string', ...
    'VariableNamingRule', 'preserve');

        if ~ismember('filename', scansTable.Properties.VariableNames)

            error('The scans TSV contains no filename column.');

        end

        scans = table2struct(scansTable);

        eventFound = false;

        chosenEvent = [];

        chosenFs = nan;

        longestEventSeconds = 0;

        loadErrors = strings(0, 1);

        % Do not trust the aggregate eyesclosed column. Search each actual

        % recording and each continuous event returned by eeg_dataselect().

        for iScan = 1:numel(scans)

            recordingName = string(scans(iScan).filename);

            if ismissing(recordingName) || strlength(strtrim(recordingName)) == 0

                continue

            end

            try

                tempCfg = [];

                tempCfg.useSubj = {char(currentSubject)};

                tempCfg.useFile = {char(recordingName)};

                singleDB = load_EEGdata(myDataPath, tempCfg);

                closedSelection = eeg_dataselect(singleDB, [], 'eyes closed');

                if isempty(closedSelection) || ~isfield(closedSelection(1), 'sub_event') ...
                        || isempty(closedSelection(1).sub_event)

                    clear singleDB closedSelection

                    continue

                end

                events = closedSelection(1).sub_event;

                for iEvent = 1:numel(events)

                    if ~isfield(events(iEvent), 'data') || isempty(events(iEvent).data) ...
                            || ~isfield(events(iEvent), 'eeg_header') ...
                            || ~isfield(events(iEvent).eeg_header, 'Fs')

                        continue

                    end

                    fs = double(events(iEvent).eeg_header.Fs);

                    nAvailable = size(events(iEvent).data, 2);

                    durationSeconds = nAvailable / fs;

                    longestEventSeconds = max(longestEventSeconds, durationSeconds);

                    % Sample-based requirement guarantees that the requested

                    % 22-second crop can actually be made without padding.

                    nRequiredRaw = round(requiredRawSeconds * fs);

                    if nAvailable >= nRequiredRaw

                        chosenEvent = events(iEvent);

                        chosenFs = fs;

                        selectedRecording(iSubject) = recordingName;

                        selectedEventIndex(iSubject) = iEvent;

                        eventDurationSeconds(iSubject) = durationSeconds;

                        eventFound = true;

                        break

                    end

                end

                clear singleDB closedSelection events

                if eventFound

                    break

                end

            catch scanME

                loadErrors(end + 1, 1) = recordingName + ": " + string(scanME.message); %#ok<SAGROW>

                clear singleDB closedSelection events

            end

        end

        if ~eventFound

            status(iSubject) = "EXCLUDED_NO_CONTINUOUS_22S_EC";

            eventDurationSeconds(iSubject) = longestEventSeconds;

            if isempty(loadErrors)

                errorMessage(iSubject) = sprintf( ...
                    'Longest detected continuous eyes-closed event was %.6f s.', ...
                    longestEventSeconds);

            else

                errorMessage(iSubject) = sprintf( ...
                    ['No qualifying event found. Longest detected event: %.6f s. ', ...
                     'Some recording loads also failed: %s'], ...
                    longestEventSeconds, strjoin(loadErrors, ' | '));

            end

            fprintf('  Excluded: longest continuous eyes-closed event = %.6f s.\n', ...
                longestEventSeconds);

            continue

        end

        %% Exact temporal selection: first 22 s, then retain seconds 2-22.

        nRequiredRaw = round(requiredRawSeconds * chosenFs);

        nDiscard = round(discardSeconds * chosenFs);

        nAnalysis = round(analysisSeconds * chosenFs);

        if nDiscard + nAnalysis ~= nRequiredRaw

            error(['Sampling-rate rounding does not divide 22 seconds into the ', ...
                   'requested 2-second discard and 20-second analysis window.']);

        end

        raw22 = chosenEvent.data(:, 1:nRequiredRaw);

        chosenEvent.data = raw22(:, nDiscard + 1:nDiscard + nAnalysis);

        if size(chosenEvent.data, 2) ~= nAnalysis

            error('Internal crop check failed: the final segment is not exactly 20 seconds.');

        end

        samplingRateHz(iSubject) = chosenFs;

        raw22Samples(iSubject) = nRequiredRaw;

        discardedSamples(iSubject) = nDiscard;

        analysedSamples(iSubject) = size(chosenEvent.data, 2);

        analysedDurationSeconds(iSubject) = analysedSamples(iSubject) / chosenFs;

        labels = string(chosenEvent.ch);

        if ~isvector(labels)

            labels = labels(:, 1);

        end

        labels = strtrim(labels(:));

        % Require only the three channels used by PSI. Preserve CAR over
        % all recorded channels, exactly as in the corrected extraction.
        idxP10 = requireChannel(labels, "P10");
        idxC4  = requireChannel(labels, "C4");
        idxP9  = requireChannel(labels, "P9");

        %% 6. PREPROCESS THE EXACT 20-SECOND SEGMENT

        [bBroad, aBroad] = butter(4, preprocessBandHz / (chosenFs / 2), 'bandpass');

        chosenEvent.data = filter(bBroad, aBroad, double(chosenEvent.data), [], 2);

        % Preserve the blink-regression method used by the reference script.

        fp1Index = find(strcmpi(labels, 'Fp1'), 1, 'first');

        if ~isempty(fp1Index)

            eogSignal = chosenEvent.data(fp1Index, :);

            if any(eogSignal ~= 0)

                for iChannel = 1:size(chosenEvent.data, 1)

                    if iChannel ~= fp1Index

                        betaBlink = chosenEvent.data(iChannel, :) / eogSignal;

                        chosenEvent.data(iChannel, :) = ...
                            chosenEvent.data(iChannel, :) - betaBlink * eogSignal;

                    end

                end

            end

        end

        chosenEvent.data = detrend(chosenEvent.data', 'constant')';

        chosenEvent.data = chosenEvent.data - mean(chosenEvent.data, 1); % CAR



        %% 7. FIELDTRIP PHASE SLOPE INDEX (PSI)
        % Keep ONLY the three requested channels after original preprocessing.
        X = chosenEvent.data([idxP10, idxC4, idxP9], :);
        if any(~isfinite(X), 'all')
            error('Preprocessed EEG contains NaN or Inf.');
        end
        samplesPerEpoch = round(psiEpochSeconds*chosenFs);
        if abs(samplesPerEpoch/chosenFs - psiEpochSeconds) > 1e-8
            error('Cannot represent a 2-s epoch accurately at this sampling rate.');
        end
        if rem(size(X,2), samplesPerEpoch) ~= 0
            error('The 20-s crop cannot be divided into exact 2-s epochs.');
        end
        nEpochs = size(X,2)/samplesPerEpoch;
        if nEpochs ~= 10
            error('Expected 10 two-second epochs, found %d.', nEpochs);
        end
        numEpochs(iSubject) = nEpochs;

        ftData = [];
        ftData.label = {'P10'; 'C4'; 'P9'};
        ftData.fsample = chosenFs;
        ftData.trial = cell(1,nEpochs);
        ftData.time = cell(1,nEpochs);
        for k = 1:nEpochs
            ix = (k-1)*samplesPerEpoch + (1:samplesPerEpoch);
            ftData.trial{k} = X(:,ix);
            ftData.time{k}  = (0:samplesPerEpoch-1)/chosenFs;
        end

        cfgFreq = [];
        cfgFreq.method = 'mtmfft';
        cfgFreq.output = 'fourier';
        cfgFreq.taper = 'hanning';
        cfgFreq.foi = frequencyGridHz;
        cfgFreq.pad = psiEpochSeconds;
        cfgFreq.keeptrials = 'yes';
        freq = ft_freqanalysis(cfgFreq, ftData);

        cfgPSI = [];
        cfgPSI.method = 'psi';
        cfgPSI.bandwidth = psiBandwidthHz; % Required in FieldTrip
        cfgPSI.normalize = 'no';
        cfgPSI.channelcmb = {'P10','C4';'P10','P9'};
        psi = ft_connectivityanalysis(cfgPSI, freq);

        % PSI output may be chan_chan_freq OR chancmb_freq depending on
        % FieldTrip version/configuration. Match channel names explicitly.
        PSI_P10_C4(iSubject) = getOrderedPSI(psi,'P10','C4',psiFrequencyHz);
        PSI_P10_P9(iSubject) = getOrderedPSI(psi,'P10','P9',psiFrequencyHz);
        if ~isfinite(PSI_P10_C4(iSubject)) || ~isfinite(PSI_P10_P9(iSubject))
            error('PSI result was not finite for both requested pairs.');
        end
        status(iSubject) = "SUCCESS";
        fprintf('  Success: %s event %d | PSI P10-C4=%+.5g, P10-P9=%+.5g\n', ...
            selectedRecording(iSubject), selectedEventIndex(iSubject), ...
            PSI_P10_C4(iSubject), PSI_P10_P9(iSubject));
        clear chosenEvent raw22 X ftData freq psi

    catch ME
        status(iSubject) = "FAILED_PROCESSING";
        PSI_P10_C4(iSubject) = nan;
        PSI_P10_P9(iSubject) = nan;
        errorMessage(iSubject) = string(getReport(ME, 'basic', 'hyperlinks', 'off'));
        fprintf('  FAILED: %s\n', ME.message);
    end
end

%% 8. OUTPUT TABLES (NO CHANGES TO EARLIER BIOMARKER FILES)
successful = status == "SUCCESS";
Results = table(subjectID(successful), group(successful), ...
    PSI_P10_C4(successful), PSI_P10_P9(successful), ...
    numEpochs(successful), ...
    'VariableNames', {'SubjectID','Group','PSI_P10_C4','PSI_P10_P9','NumTwoSecondEpochs'});
QC = table(subjectID,group,status,selectedRecording,selectedEventIndex, ...
    eventDurationSeconds,samplingRateHz,raw22Samples,discardedSamples, ...
    analysedSamples,analysedDurationSeconds,numEpochs, ...
    PSI_P10_C4,PSI_P10_P9,errorMessage, ...
    'VariableNames', {'SubjectID','Group','Status','SelectedRecording', ...
    'SelectedEventIndex','OriginalEventDurationSeconds','SamplingRateHz', ...
    'Raw22SecondSamples','DiscardedFirst2SecondSamples', ...
    'Analysed20SecondSamples','AnalysedDurationSeconds','NumTwoSecondEpochs', ...
    'PSI_P10_C4','PSI_P10_P9','ErrorMessage'});

outFolder = fullfile(myDataPath.proj_diroutput,'PSI_Directionality_EyesClosed');
if ~isfolder(outFolder); mkdir(outFolder); end
outResults = fullfile(outFolder,'PSI_P10C4_P10P9_EyesClosed.xlsx');
outQC = fullfile(outFolder,'PSI_P10C4_P10P9_QC.xlsx');
writetable(Results,outResults);
writetable(QC,outQC);
fprintf('\nPSI completed: %d/%d successful.\n',nnz(successful),nSubjects);
fprintf('Results: %s\nQC: %s\n',outResults,outQC);

%% LOCAL FUNCTIONS
function index = requireChannel(labels,requestedLabel)
    matches = find(strcmpi(labels,requestedLabel));
    if numel(matches) ~= 1
        error('Expected exactly one channel %s; found %d.',requestedLabel,numel(matches));
    end
    index = matches;
end

function value = getOrderedPSI(psi, first, second, targetFreq)
    if ~isfield(psi,'freq') || ~isfield(psi,'psispctrm')
        error('FieldTrip PSI output is missing freq or psispctrm.');
    end
    idxF = find(abs(double(psi.freq)-targetFreq) < 1e-7);
    if numel(idxF) ~= 1
        error('Expected exactly one PSI bin at %.2f Hz.',targetFreq);
    end
    spectra = psi.psispctrm;
    if isfield(psi,'labelcmb') && ~isempty(psi.labelcmb)
        pair = string(psi.labelcmb);
        idx = find(strcmpi(pair(:,1),first) & strcmpi(pair(:,2),second));
        rev = find(strcmpi(pair(:,1),second) & strcmpi(pair(:,2),first));
        if numel(idx)==1
            value = spectra(idx,idxF);
        elseif numel(rev)==1
            value = -spectra(rev,idxF);
        else
            error('Requested PSI pair %s-%s absent from labelcmb.',first,second);
        end
    elseif isfield(psi,'label')
        names = string(psi.label);
        idx1 = find(strcmpi(names,first));
        idx2 = find(strcmpi(names,second));
        if numel(idx1)~=1 || numel(idx2)~=1
            error('Requested PSI channels %s / %s absent from labels.',first,second);
        end
        value = spectra(idx1,idx2,idxF);
    else
        error('Unrecognized FieldTrip PSI channel representation.');
    end
    value = double(value);
    if ~isscalar(value)
        error('PSI extraction returned multiple values instead of one.');
    end
end

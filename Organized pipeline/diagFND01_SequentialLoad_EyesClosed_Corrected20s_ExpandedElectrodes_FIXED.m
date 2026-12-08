%% CORRECTED MEMORY-SAFE EYES-CLOSED BIOMARKER PIPELINE

% For each subject, this script:

%   1. Searches every listed recording and every continuous eyes-closed event.

%   2. Requires at least 22.000 seconds in ONE continuous event.

%   3. Takes exactly the first 22 seconds of that event.

%   4. Discards the first 2 seconds and analyses exactly the next 20 seconds.

%   5. Extracts absolute/relative alpha power for 13 electrodes and 16 individual PLIs.

%   6. Writes a biomarker table plus a subject-by-subject QC/audit table.

%

% IMPORTANT:

%   - No aggregate eyes-closed duration is used for eligibility.

%   - No artificial/fallback biomarker values are generated.

%   - Failed or ineligible subjects are recorded in QC, not as zeroes.

% Extended extraction with P8/P4 and P7/P3; no PLI aggregates.

clearvars

close all

clc

%% 1. SETTINGS

requiredRawSeconds = 22;

discardSeconds     = 2;

analysisSeconds    = 20;

alphaBandHz        = [8 12];

preprocessBandHz   = [1 40];

% Set this to "all" to process every BIDS participant folder, or use a

% bracketed list such as "[sub-Vr03], [sub-Vr08]" for a test run.

subjectSelection = "all"; % For testing: "[sub-Vr03]" (replace with a real ID)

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

group = strings(nSubjects, 1);

status = repmat("NOT_PROCESSED", nSubjects, 1);

errorMessage = strings(nSubjects, 1);

selectedRecording = strings(nSubjects, 1);

selectedEventIndex = nan(nSubjects, 1);

eventDurationSeconds = nan(nSubjects, 1);

samplingRateHz = nan(nSubjects, 1);

raw22Samples = nan(nSubjects, 1);

discardedSamples = nan(nSubjects, 1);

analysedSamples = nan(nSubjects, 1);

analysedDurationSeconds = nan(nSubjects, 1);

channelNames = ["O1", "O2", "P9", "P10", "T7", "T8", "Cz", "C3", "C4", "P8", "P4", "P7", "P3"];

nChannelsOfInterest = numel(channelNames);

absoluteAlpha = nan(nSubjects, nChannelsOfInterest);

relativeAlpha = nan(nSubjects, nChannelsOfInterest);

% Keep each PLI connection as a separate subject-level biomarker.
% Right-versus-left homologous pairs, followed by sensorimotor-rTPJ pairs.
interhemisphericPairs = ["P10", "P9"; "T8", "T7"; "P8", "P7"; "P4", "P3"];
rTPJChannels = ["P10", "T8", "P8", "P4"];
sensorimotorChannels = ["C3", "Cz", "C4"];

pliPairs = interhemisphericPairs;
for iSM = 1:numel(sensorimotorChannels)
    for iRTPJ = 1:numel(rTPJChannels)
        pliPairs(end + 1, :) = [sensorimotorChannels(iSM), rTPJChannels(iRTPJ)]; %#ok<AGROW>
    end
end

pliNames = "PLI_" + pliPairs(:, 1) + "_" + pliPairs(:, 2);
pliValues = nan(nSubjects, size(pliPairs, 1));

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

        channelIndex = nan(1, nChannelsOfInterest);

        for iChannel = 1:nChannelsOfInterest

            channelIndex(iChannel) = requireChannel(labels, channelNames(iChannel));

        end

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

        %% 7. ABSOLUTE AND RELATIVE ALPHA POWER

        alphaPower = eeg_freqanalysis(chosenEvent, 'alpha', 'meanpower');

        deltaPower = eeg_freqanalysis(chosenEvent, 'delta', 'meanpower');

        thetaPower = eeg_freqanalysis(chosenEvent, 'theta', 'meanpower');

        betaPower = eeg_freqanalysis(chosenEvent, 'beta', 'meanpower');

        broadbandPower = deltaPower + thetaPower + alphaPower + betaPower;

        alphaRelative = alphaPower ./ (broadbandPower + eps);

        for iChannel = 1:nChannelsOfInterest

            idx = channelIndex(iChannel);

            absoluteAlpha(iSubject, iChannel) = mean(alphaPower(idx, :), 'all');

            relativeAlpha(iSubject, iChannel) = mean(alphaRelative(idx, :), 'all');

        end

        %% 8. TARGETED ALPHA-BAND PLI

        [bAlpha, aAlpha] = butter(4, alphaBandHz / (chosenFs / 2), 'bandpass');

        alphaData = filter(bAlpha, aAlpha, chosenEvent.data, [], 2);

        phaseAngles = angle(hilbert(alphaData'));

        % Compute exactly the requested 4 interhemispheric and 12
       % sensorimotor-rTPJ connections. No network averages.
       for iPair = 1:size(pliPairs, 1)
           idxA = channelIndex(channelNames == pliPairs(iPair, 1));
           idxB = channelIndex(channelNames == pliPairs(iPair, 2));
           pliValues(iSubject, iPair) = phaseLagIndex(phaseAngles, idxA, idxB);
       end

       status(iSubject) = "SUCCESS";

        fprintf(['  Success: recording %s, event %d, original %.6f s, ', ...
                 'analysed %.6f s.\n'], ...
            selectedRecording(iSubject), selectedEventIndex(iSubject), ...
            eventDurationSeconds(iSubject), analysedDurationSeconds(iSubject));

        clear chosenEvent raw22 alphaData phaseAngles alphaPower deltaPower

        clear thetaPower betaPower broadbandPower alphaRelative

    catch ME

        status(iSubject) = "FAILED_PROCESSING";

        errorMessage(iSubject) = string(getReport(ME, 'basic', 'hyperlinks', 'off'));

        fprintf('  FAILED: %s\n', ME.message);

    end

end

%% 9. CREATE BIOMARKER AND QC TABLES

successful = status == "SUCCESS";

% Assemble power columns automatically from channelNames so additional
% channels are not accidentally omitted or mismatched in the CSV.
absNames = cellstr("AbsAlpha_" + channelNames);
relNames = cellstr("RelAlpha_" + channelNames);

BiomarkerSummaryTable = table(subjectID(successful), group(successful), ...
    'VariableNames', {'SubjectID', 'Group'});

absTable = array2table(absoluteAlpha(successful, :), ...
    'VariableNames', absNames);
relTable = array2table(relativeAlpha(successful, :), ...
    'VariableNames', relNames);
pliTable = array2table(pliValues(successful, :), ...
    'VariableNames', cellstr(pliNames));

BiomarkerSummaryTable = [BiomarkerSummaryTable, absTable, relTable, pliTable];

QCTable = table(subjectID, group, status, selectedRecording, selectedEventIndex, ...
    eventDurationSeconds, samplingRateHz, raw22Samples, discardedSamples, ...
    analysedSamples, analysedDurationSeconds, errorMessage, ...
    'VariableNames', {'SubjectID', 'Group', 'Status', 'SelectedRecording', ...
    'SelectedEventIndex', 'OriginalEventDurationSeconds', 'SamplingRateHz', ...
    'Raw22SecondSamples', 'DiscardedFirst2SecondSamples', ...
    'Analysed20SecondSamples', 'AnalysedDurationSeconds', 'ErrorMessage'});

biomarkerFile = fullfile(myDataPath.proj_diroutput, ...
    'BiomarkerSummaryTable_EyesClosed_Corrected20s_ExpandedElectrodes.csv');

qcFile = fullfile(myDataPath.proj_diroutput, ...
    'QC_EyesClosed_Corrected20s_ExpandedElectrodes.csv');

writetable(BiomarkerSummaryTable, biomarkerFile);

writetable(QCTable, qcFile);

fprintf('\n============================================================\n');

fprintf('CORRECTED EYES-CLOSED RUN COMPLETE\n');

fprintf('Successful: %d/%d\n', nnz(successful), nSubjects);

fprintf('Biomarkers: %s\n', biomarkerFile);

fprintf('QC audit:   %s\n', qcFile);

fprintf('============================================================\n');

%% LOCAL FUNCTIONS

function index = requireChannel(labels, requestedLabel)

% Return one unambiguous, case-insensitive channel index or stop the subject.

matches = find(strcmpi(labels, requestedLabel));

if isempty(matches)

    error('Required EEG channel %s is missing.', requestedLabel);

end

if numel(matches) > 1

    error('Required EEG channel %s occurs more than once.', requestedLabel);

end

index = matches;

end

function pli = phaseLagIndex(phaseAngles, channelA, channelB)

% Traditional PLI: |mean(sign(sin(delta phase)))|.

values = sign(sin(phaseAngles(:, channelA) - phaseAngles(:, channelB)));

values = values(isfinite(values));

if isempty(values)

    pli = nan;

else

    pli = abs(mean(values));

end

end

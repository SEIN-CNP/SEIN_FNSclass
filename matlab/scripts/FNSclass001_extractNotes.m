% - this script makes a list of the complete database in a certain repository
% - it then loads only the notes from subjects included in this study FNSclass
% - it only extracts notes from seizures that are defined with Sx_begin and
%   Sx_end

% Dorien van Blooijs, SEIN Zwolle 2026

%% SET PATHS
clear
close all
clc

% add current path
rootPath = matlab.desktop.editor.getActiveFilename;
RepoPath = fileparts(rootPath);
matlabFolder = strfind(RepoPath,'matlab');
addpath(genpath(RepoPath(1:matlabFolder+6)));

% set other paths
myDataPath = FNSclass_setLocalDataPath(1);

% housekeeping
clear matlabFolder RepoPath rootPath

%% MAKE OVERVIEW OF COMPLETE DATABASE

dbContent = overviewDb(myDataPath);

if isempty(dbContent)
    warning('dbContent is empty. Check repository.')
end

%% SELECT PATIENT AND EEG-FILE

codelist = readtable(fullfile(myDataPath.proj_dirinputKey,'codelist_naam_class.xlsx'),"Sheet","complete","VariableNamingRule","preserve");

for nSubj = 11:size(codelist,1) 
    if ~isempty(codelist.code{nSubj}) && codelist.FNSClass(nSubj) == 1 % if the subject is included in this study

        idxPat = find(strcmpi([dbContent(:).subj_surname],codelist.surname{nSubj}) & strcmpi([dbContent(:).subj_name],codelist.name{nSubj}));

        if size(idxPat,2) > 1
            error('More than one patient that has the same name: patient %s %s',codelist.surname{nSubj}, codelist.name{nSubj})
        elseif size(idxPat,2) < 1
            warning('No patients are found with this name: patient %s %s',codelist.surname{nSubj}, codelist.name{nSubj})
        else


            modus = 'Subject'; % select all EEGs of a specific subject
            cfg = selectSubject(myDataPath,modus,dbContent(idxPat).foldername);
            cfg.codename = codelist.code{nSubj};

            clear modus idxPat

            %% FIND SESSIONS AND RUNS OF ALL FILES OF THIS PATIENT

            [recdate,fs] = findSessionsRuns(myDataPath, cfg);

            %% EXTRACT NOTES
            % pre-allocation
            fileAnnotations = cell(size(cfg.eeg_label,2),1);

            for nFile = 1:size(cfg.eeg_label,2)

                fileName = fullfile(myDataPath(1).proj_dirinput,cfg.sub_label,cfg.eeg_label{nFile});

                % EXTRACT NOTES
                annotationsTRC = extractNotesTRC(fileName);

                % change samples to datetimes
                for nNote = 1:size(annotationsTRC,1)
                    annotationsTRC{nNote,3} = recdate(nFile) + seconds(annotationsTRC{nNote,1} /fs{nFile});
                end
                fileAnnotations{nFile} = annotationsTRC;

%                 fprintf('File %d of %d\n',nFile,size(cfg.eeg_label,2))
            end % for each nFile

            % combine all annotations into one file, remove empty notes, and
            % sort annotations chronologically
            allAnnotations = vertcat(fileAnnotations{:});
            allAnnotations(cellfun(@isempty,allAnnotations(:,1)),:)=[];
            [~,I] =  sort(vertcat(allAnnotations{:,3}), 'ascend');
            allAnnotations = allAnnotations(I,:);

            disp('All annotations of all files are combined.')

            clear annotationsTRC fileAnnotations fileName nFile nNote I

            %% ONLY EXTRACT WHEN SX_begin and SX_einde is used.
            pattern = ["S" + digitsPattern + "_begin", "S" + digitsPattern + "_eind"] ;
            eventTypes = ["NN", "NI","MV", "HI","P"]; 
            FNSclass = struct();

            Sx_begin = find(contains(allAnnotations(:,2),pattern(1))==1);
            Sx_eind = find(contains(allAnnotations(:,2),pattern(2))==1);
            szSemiol = find(contains(allAnnotations(:,2), eventTypes) & contains(allAnnotations(:,2), digitsPattern)); % Observer1: e.g. NN (2), Observer 2: NN 2, FNS: NN 2

            if ~isempty(szSemiol) % there is an actual annotation of semiology of a seizure
                for nSz = 1:size(Sx_begin,1)

                    idx = szSemiol > Sx_begin(nSz) & szSemiol <Sx_eind(nSz);

                    FNSclass(nSz).sznum(1:sum(idx)+2,1) = deal(intersect(str2double(extractBetween(allAnnotations{Sx_begin(nSz),2},'S','_begin')), str2double(extractBetween(allAnnotations{Sx_eind(nSz),2},'S','_eind')))); % check whether Sx_begin and Sx_einde use the same number of seizure
                    FNSclass(nSz).orig = [allAnnotations{Sx_begin(nSz),2} ;allAnnotations(szSemiol(idx),2); allAnnotations{Sx_eind(nSz),2}];
                    szSemiolClass = extractBefore(allAnnotations(szSemiol(idx),2),' ');
                    FNSclass(nSz).szSemiolClass = [{'S_begin'}; szSemiolClass(:); {'S_eind'}];

                    szSemiolCert = regexp(allAnnotations(szSemiol(idx),2), '\d+', 'match');
                    for n = 1:size(szSemiolCert,1)
                        if ~isempty(szSemiolCert{n})
                            szSemiolCert{n} = szSemiolCert{n}{:};
                        else
                            szSemiolCert{n} = szSemiolCert{n};
                        end
                    end
                    FNSclass(nSz).szSemiolCert = [999; str2double(szSemiolCert); 999];

                    FNSclass(nSz).szSemiolStart = allAnnotations([Sx_begin(nSz);Sx_begin(nSz); szSemiol(idx)],3);
                    FNSclass(nSz).szSemiolStop = allAnnotations([Sx_eind(nSz); szSemiol(idx); Sx_eind(nSz)],3);
                    FNSclass(nSz).szSemiolStop(sum(idx)+1) = allAnnotations(Sx_eind(nSz),3); % last annotated semiology should be equal to end of seizure

%                     fprintf('FNS seizure %d of %d\n',nSz,size(Sx_begin,1))

                end

                clear szSemiol eventTypes idx nSz pattern Sx_begin Sx_eind

                disp('All FNS seizures are categorised.')

                %% SAVE FNS_CLASS

                if contains(myDataPath(1).proj_dirinput,'MMFNS')
                    observer = 'CD';
                elseif contains(myDataPath(1).proj_dirinput,'Earelecpr_observer1')
                    observer = 'AMM';
                elseif contains(myDataPath(1).proj_dirinput,'Earelecpr_observer2')
                    observer = 'JK';
                end

                fileAnnot = sprintf('subj-%s_events_observer-%s.xlsx', cfg.codename,observer);

                excelTable = table(vertcat(FNSclass(:).sznum), ...
                    vertcat(FNSclass(:).orig),...
                    vertcat(FNSclass(:).szSemiolClass),...
                    vertcat(FNSclass(:).szSemiolCert),...
                    vertcat(FNSclass(:).szSemiolStart),...
                    vertcat(FNSclass(:).szSemiolStop),...
                    'VariableNames',["seizureNum","orig","classificatie","zekerheid","eventStart","eventStop"]);

                % first delete the existing file, then save the file again. Otherwise,
                % previous data remain in the file if it is not overwritten...
                delete(fullfile(myDataPath.proj_diroutput ,fileAnnot))
                writetable(excelTable,fullfile(myDataPath.proj_diroutput ,fileAnnot))

                fprintf('Saved %s \n', fullfile(myDataPath.proj_diroutput ,fileAnnot))

            end
            fprintf('Subject %d of %d.\n',nSubj,size(codelist,1))
        end
    end
end
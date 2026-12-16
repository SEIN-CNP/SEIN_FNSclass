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

%% SET PARAMETERS
szSemiolTypes(1,:) = ["NN", "NI","MV", "HI","P","?"]; % TODO: ook nog iets van not classified als categorie?
szSemiolTypes(2,:) = 1:6;
observer(1,:) = ["CD", "AMM", "JK"];
observer(2,:) = 1:3;
fs = 256;

%% LOAD ALL EXCEL FILES

fileNames = dir(myDataPath.proj_diroutput);

FNSclass = struct();
countSub = 1;

for nFile = 1:size(fileNames,1)

    if contains(fileNames(nFile).name,'subj-Class')

        % subject label & observer
        sub_label = str2double(extractBetween(fileNames(nFile).name,'subj-Class','_events'));
        observer_label = extractBetween(fileNames(nFile).name,'observer-','.xlsx');
        idxObserver = strcmpi(observer(1,:),observer_label);

        if countSub == 1 && isempty(fields(FNSclass)) % for first file with FNS semiology
            FNSclass(countSub).sub_label = sub_label;
            idxSubj = countSub;

        elseif any([FNSclass(:).sub_label] == sub_label) % check if subject is already in struct

            idxSubj = [FNSclass(:).sub_label] == sub_label;
            FNSclass(idxSubj).sub_label = sub_label;

        else
            countSub = countSub + 1;
            FNSclass(countSub).sub_label = sub_label;
            idxSubj = countSub;
        end

        annots = readtable(fullfile(fileNames(nFile).folder,fileNames(nFile).name),"VariableNamingRule","preserve");

        S_begin = find(contains(annots.classificatie,'S_begin'));
        S_eind = find(contains(annots.classificatie,'S_eind'));

        % DETERMINE DURATION OF EACH ANNOTATED SEMIOLOGY
        for nSz = 1:size(S_begin,1)

            % pre-allocation
            szDuration = zeros(S_eind(nSz)-S_begin(nSz)-1,1);
            szCert = zeros(S_eind(nSz)-S_begin(nSz)-1,1);
            szClass = zeros(S_eind(nSz)-S_begin(nSz)-1,1);
            semiologyMat = cell(S_eind(nSz)-S_begin(nSz)-1,1);

            countAnnot = 1; % for each annotation

            for nAnnots = S_begin(nSz)+1:S_eind(nSz)-1 % for each semiology annotation

                szDuration(countAnnot) = seconds((annots.eventStop(nAnnots)) - (annots.eventStart(nAnnots))) ;

                idxclass = strcmpi(szSemiolTypes(1,:),annots.classificatie(nAnnots));
                if sum(idxclass) == 1 % one classification is found
                    szClass(countAnnot) = str2double(szSemiolTypes(2,idxclass));
                else
                    szClass(countAnnot) = 6;
                end

                semiologyMat{countAnnot} = repmat(szClass(countAnnot),round(szDuration(countAnnot)*fs),1); % samples
                szCert(countAnnot) = annots.zekerheid(nAnnots);
                countAnnot = countAnnot + 1;
            end

            seizureNum = annots.seizureNum(S_begin(nSz));

            if ~isempty(szDuration)
                FNSclass(idxSubj).sz(seizureNum).obs(idxObserver).eventStart = seconds(annots.eventStart(S_begin(nSz)+1:S_eind(nSz)-1) - annots.eventStart(S_begin(nSz)));
                FNSclass(idxSubj).sz(seizureNum).obs(idxObserver).eventDuration = szDuration;
                FNSclass(idxSubj).sz(seizureNum).obs(idxObserver).eventClass = szClass;
                FNSclass(idxSubj).sz(seizureNum).obs(idxObserver).eventCert = szCert;
                FNSclass(idxSubj).sz(seizureNum).semiologyMat(:,idxObserver) = vertcat(semiologyMat{:});
            end
        end
        fprintf('%s is categorized. \n',fileNames(nFile).name)

    end
end

disp('All excel-files are put in structures for further analysis.')

clear annots countSub szClass szDuration fileNames idxclass idxObserver idxSubj nAnnots nSz nFile S_begin S_eind semiologyMat sub_label

%% PLOT SEMIOLOGY
figCount = 1;
cmap = colormap(parula(size(szSemiolTypes,2)+1));
eqmap = colormap(gray(3));

close all

for nSubj = 1:size(FNSclass,2)

    for nSz = 1:size(FNSclass(nSubj).sz,2)
        if ~isempty(FNSclass(nSubj).sz(nSz).semiologyMat)
            % FIND EQUAL PARTS IN SEMIOLOGY CLASSIFICATION
            semiologyMat = FNSclass(nSubj).sz(nSz).semiologyMat;
            EqSemi = nan(size(semiologyMat,1),1);
            for nEpoch = 1:size(semiologyMat,1)
                EqSemi(nEpoch) = size(unique(semiologyMat(nEpoch,:)),2); % find whether 1,2 or 3 categories are found per sample
            end

            nReps = diff([0; find(diff(EqSemi)); numel(EqSemi)]);
            catSemiology = mat2cell(EqSemi,nReps,1);

            figure(figCount),
            hold on
            for nObs = 1:3
                if nObs <= size(FNSclass(nSubj).sz(nSz).obs,2) % if the observer has annotated events in a seizure
                    for nAnnot = 1:size(FNSclass(nSubj).sz(nSz).obs(nObs).eventStart,1)
                        %                 rectangle('Position',[FNSclass(nSubj).event(nEvent).obs(nObs).eventStart(nAnnot), nObs-0.4,FNSclass(nSubj).event(nEvent).obs(nObs).eventDuration(nAnnot),0.8],...
                        %                     'FaceColor',cmap(FNSclass(nSubj).event(nEvent).obs(nObs).eventClass(nAnnot),:),'FaceAlpha',0.3)
                        X = [FNSclass(nSubj).sz(nSz).obs(nObs).eventStart(nAnnot), ...
                            FNSclass(nSubj).sz(nSz).obs(nObs).eventStart(nAnnot), ...
                            FNSclass(nSubj).sz(nSz).obs(nObs).eventStart(nAnnot) + FNSclass(nSubj).sz(nSz).obs(nObs).eventDuration(nAnnot), ...
                            FNSclass(nSubj).sz(nSz).obs(nObs).eventStart(nAnnot) + FNSclass(nSubj).sz(nSz).obs(nObs).eventDuration(nAnnot)];
                        Y = [nObs-0.4, nObs+0.4, nObs+0.4, nObs-0.4];
                        %                     transAlpha = (FNSclass(nSubj).event(nEvent).obs(nObs).eventCert(nAnnot)/3);
                        %                     if isnan(transAlpha)
                        %                         transAlpha = 0.1;
                        %                     end
                        transAlpha = 1;
                        h(FNSclass(nSubj).sz(nSz).obs(nObs).eventClass(nAnnot)) = patch(X,Y,cmap(FNSclass(nSubj).sz(nSz).obs(nObs).eventClass(nAnnot),:),...
                            'FaceAlpha',transAlpha);
                    end
                end
            end

            % ADD EQUAL CLASSIFICATION
            startPatch = 0;
            for nPatch = 1:size(catSemiology,1)
                X = [startPatch, startPatch + (size(catSemiology{nPatch},1)/fs),...
                    startPatch + (size(catSemiology{nPatch},1)/fs), startPatch];
                Y = [4-0.4, 4-0.4, 4+0.4, 4+0.4];
                patch(X,Y, eqmap(catSemiology{nPatch}(1),:))
                startPatch = startPatch + (size(catSemiology{nPatch},1)/fs);
            end

            ax = gca;
            ax.XLabel.String = 'Duration (s)';
            ax.YLabel.String = 'Observer';
            ax.YTick = str2double(observer(2,:));
            ax.YTickLabel = observer(1,:);
            title(sprintf('subject Class0%d FNS sz %d', FNSclass(nSubj).sub_label, nSz))
            ax.YLim = ([0 5]);

            checkGraph = isgraphics(h);
            legend(h(checkGraph),szSemiolTypes(1,checkGraph),'Location', 'bestoutside')

            figureName = sprintf('%s\\subj-Class0%d_sz%d',...
                myDataPath.proj_dirFigures, FNSclass(nSubj).sub_label, nSz);

            set(gcf,'PaperPositionMode','auto')
            print('-dpng','-r300',figureName)
            print('-vector','-depsc',figureName)

            fprintf('Figure is saved as .png and .eps in \n %s \n',figureName)
%             figCount = figCount +1;

            close(gcf)
            clear h
        end
    end
end

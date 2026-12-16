% this function reads the binary file of all EEGfiles that are present in a
% specific subject folder.

% INPUT:
% myDataPath.proj_dirinput (string) - directory name where the trc-files
%                                     are located
% cfg.sub_label (string)            - name of the folder where the trc-files are
%                                     located
% cfg.eeg_label{1 x X} (strings)    - X names of the trc-files to write
%                                     annotations to

% OUTPUT:
% rec1date  - the date of the first trc-file of each session
% recdate   - the dates of all trc-files
% session   - to which session each trc-file belongs (assumption: each new
%             session starts if there is > 5 dags between consecutive
%             trc-files in a patient

% Copyright (C) 2022 Dorien van Blooijs, SEIN Zwolle, the Netherlands

function [recdate, fs] = findSessionsRuns(myDataPath, cfg)
% [rec1date, recdate, session, run, age, birthdate] = findSessionsRuns(myDataPath, cfg)

% pre-allocation
recdate = NaT(size(cfg.eeg_label,2),1);
fs = cell(size(cfg.eeg_label,2),1);

% birthdate = NaT(size(cfg.eeg_label,2),1);
% age = NaN(size(cfg.eeg_label,2),1);

%% BIRTHDATE AND RECORDING DATES
for nFile = 1:size(cfg.eeg_label,2)

    filename = fullfile(myDataPath(1).proj_dirinput,cfg.sub_label,cfg.eeg_label{nFile});

    % ---------------- Opening File------------------
    fid = fopen(filename,'rb');
    if fid == -1
        error('Can''t open *.trc file')
    end

    % CHECK IF HEADER TYPE = 4, OTHERWISE CODE DOES NOT WORK CORRECTLY
    fseek(fid,175,-1);
    Header_Type = fread(fid,1,'uchar');
    if Header_Type ~= 4
        error('*.trc file is not Micromed System98 Header type 4')
    end

    % ---------------- Find birth date ---------------------------
    %     fseek(fid,106,-1);
    %     birthmonth = fread(fid,1,'uchar');
    %     birthday = fread(fid,1,'uchar');
    %     birthyear = str2double(num2str(fread(fid,1,'uchar')+1900));

    % ---------------- Find recording info: date & time ----------
    fseek(fid,128,-1);
    recday = fread(fid,1,'uchar');
    recmonth = fread(fid,1,'uchar');
    recyear = str2double(num2str(fread(fid,1,'uchar')+1900));

    fseek(fid,131,-1);
    rechour = fread(fid,1,'char');
    recmin = fread(fid,1,'char');
    recsec = fread(fid,1,'char');

    recdate(nFile) = datetime([recyear,  recmonth, recday, rechour, recmin, recsec]);
    %     birthdate(nFile) = datetime([birthyear, birthmonth, birthday]);
    %     age_temp = between(birthdate(nFile),recdate(nFile));
    %     age(nFile) = split(age_temp,"years");

    % FIND SAMPLE FREQUENCY
    fseek(fid,146,-1);
    fs_file = fread(fid,1,'uint16');

    fs{nFile} = fs_file;

%     fprintf('File %d of %d \n',nFile,size(cfg.eeg_label,2))
end

disp('Dates of recordings are collected')

% % check whether the same birthdate is written in each trc-file!
% if size(unique(birthdate),1) >1
%     error('More than one specific birthdate is mentioned in the trc-files of this subject!')
% end

%% NUMBER OF SESSIONS

% test for multiple sessions (by randomly adding extra days and creating
% multiple sessions)
% recdate = recdate + randi([3,20],size(cfg.eeg_label,2),1);

% it is the same session if the difference between dates is <5 days
% (workweek)
% [recdateSorted,I] = sort(recdate);
% if any(diff(recdateSorted)>5) % if difference between two consecutive recordings is more than 5 days --> more than 1 session
%
%     sesnum = input('Does this patient have more than one session? [y/n]: ','s');
%
%     if strcmpi(sesnum,'y') % this patient has more than 1 session
%
%         newsessionStart = [1; (find(diff(recdateSorted)>5) +1)];
%         sescount = input(sprintf('How many sessions does this patient have? [%d]: ',size(newsessionStart,1)));
%
%     end
% else
%     newsessionStart = 1;
%     sescount = 1;
% end

%% possible date of first recording of each session

% rec1date = NaT(size(newsessionStart,1),1);
% for m = 1:size(newsessionStart,1)
%     rec1date(m) = recdateSorted(newsessionStart(m));
% end
%
% for session = 1:sescount
%     eegstring = input(sprintf('Is the date of the first recording of session %d %s? [y/n] : ',session, datestr(rec1date(session),'yyyy/mm/dd')),'s');
%     if strcmpi(eegstring,'y')
%         % do nothing since this date is correct
%     else
%         rec1_temp = input('What is the correct date? [yyyy/mm/dd]: ','s');
%         rec1date(session) = datetime(rec1_temp,'InputFormat','yyyy/MM/dd');
%     end
% end
%
% session_temp = 1:sescount;

%%

% pre-allocation
% session = NaN(size(cfg.eeg_label,2),1);
% run = NaN(size(cfg.eeg_label,2),1);
%
% for nFile = 1:size(cfg.eeg_label,2)

% find session
%     idx_ses = find(nFile >= newsessionStart,1,'last');
%     session(I(nFile)) = session_temp(idx_ses);

% find run
%     run(I(nFile)) = day(recdate(I(nFile))) - day(rec1date(idx_ses))+1;
%
% end

end
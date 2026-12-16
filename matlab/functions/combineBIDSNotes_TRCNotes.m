% this function combines the notes read from the binary trc-file, merges it
% with the notes we would like to add in the binary trc-file, orders them
% in chronological order and removes the duplicate annotations. All these
% steps are taken to enable automatic conversion to the Brain Imaging Data
% Structure (BIDS).

% INPUT: 
% fileName          - directory folder and file where the trc-file is 
%                     located
% annotationsTRC    - the original annotations extracted from the TRC-file
%                     (cell: column 1: sample, column 2: note)
% bidsNotes         - struct with notes that should be added in the
%                     TRC-file. session, run, recdate are REQUIRED, others
%                     are optional. 

% OUTPUT:
% annotationsUnique - a combined set of unique annotations that should be
%                     written to the trc-file in a next step

% Copyright (C) 2022 Dorien van Blooijs, SEIN Zwolle, the Netherlands

function annotationsUnique = combineBIDSNotes_TRCNotes(fileName, annotationsTRC, bidsNotes)

%%  EXTRACT ANNOTATIONS FROM BIDSNOTES
% session = bidsNotes.session;
% run = bidsNotes.run;
% recdate = bidsNotes.recdate;
% if any(contains(fieldnames(bidsNotes),'age'))
%     age = bidsNotes.age;
% end

if any(contains(fieldnames(bidsNotes),'task'))
    task = bidsNotes.task;
end

%% ADD ANNOTATIONS, MERGE AND ORDER THEM IN CHRONOLOGICAL ORDER

fs = extractFsTRC(fileName);
nCount = 1;

% add these annotations in the beginning of the trc-file:
% SESSION
% annotationsAdd{nCount,1} = fs;
% annotationsAdd{nCount,2} = ['Ses;', pad(num2str(session),2,'left','0')];
% nCount = nCount+1;

% RUN
annotationsAdd{nCount,1} = 2*fs;
annotationsAdd{nCount,2} = run;
% % annotationsAdd{nCount,2} = ['Run;day' pad(num2str(run),2,'left','0'), '-',... 
% %         pad(num2str(hour(recdate)),2,'left','0'), ':', ...
% %         pad(num2str(minute(recdate)),2,'left','0')];
nCount = nCount+1;

% BAD-ELECTRODES
annotationsAdd{nCount,1} = 3*fs;
annotationsAdd{nCount,2} = 'Bad;';
nCount = nCount+1;

% AGE
% if exist('age','var')
%     annotationsAdd{nCount,1} = 4*fs;
%     annotationsAdd{nCount,2} = ['Age;' num2str(age)];
%     nCount = nCount+1;
% end

% TASK
if exist('task','var')
    annotationsAdd{nCount,1} = 5*fs;
    annotationsAdd{nCount,2} = task;
else
%     task = input('What is the main task in this file? [rest/hv/lfp/sleep etc]: ','s')';
    annotationsAdd{nCount,1} = 5*fs;
    annotationsAdd{nCount,2} = 'Task;'; %['Task;', task];    
end

if ~isempty(annotationsTRC{1})
    annotationsAll = vertcat(annotationsTRC,annotationsAdd);
else
    annotationsAll = annotationsAdd;
end

[~,I] = sort([annotationsAll{:,1}]);
annotationsSorted = annotationsAll(I,:);

%% delete duplicated annotations

[~,~,ic1] = unique([annotationsSorted{:,1}],'stable'); % find duplicate samples
[~,~,ic2] = unique(annotationsSorted(:,2),'stable'); % find duplicate texts

% make sure that the annotation note is an exact duplicate, so both in
% sample and in text! Otherwise, keep both and check manually
ib = NaN(1);
count = 1;
for ii = 1:max(ic1)
    val = find(ic1 == ii);
    if size(val,1) == 2 % if samples are duplicate, check whether text is duplicate
        if ic2(val(1)) == ic2(val(2)) % if texts are duplicate
            ib(count) = val(1);
            count = count+1;
        end
    elseif size(val,1) == 1
        ib(count) = val(1);
        count = count+1;
    end
    
end

annotationsUnique = horzcat(annotationsSorted(ib,1), annotationsSorted(ib,2));

end


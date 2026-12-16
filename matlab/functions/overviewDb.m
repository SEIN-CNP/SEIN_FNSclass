function dbContent = overviewDb(myDataPath)

Db =  dir(fullfile(myDataPath(1).proj_dirinput));
idxPat = find(contains({Db(:).name},'PAT_'));

% pre-allocation
dbContent = struct();

for nDb = idxPat

    filenames = dir(fullfile(Db(nDb).folder, Db(nDb).name));
    idxEEG = find(contains({filenames(:).name},'EEG_'));
    filename = fullfile(filenames(idxEEG(1)).folder, filenames(idxEEG(1)).name);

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

    fseek(fid,64,-1);
    subj_surname   = fread(fid,22,'*char')';

    fseek(fid,86,-1);
    subj_name   = fread(fid,20,'*char')';

    fprintf('surname: %s\n',subj_surname)
    fprintf('name: %s\n',subj_name)

    dbContent(nDb).foldername = Db(nDb).name;
    dbContent(nDb).subj_surname = string(deblank(subj_surname));
    dbContent(nDb).subj_name = string(deblank(subj_name));
    
end

fun = @(s) all(structfun(@isempty,s));
idx = arrayfun(fun,dbContent);
dbContent(idx)=[]; % remove the empty elements




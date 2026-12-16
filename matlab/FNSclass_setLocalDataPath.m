function myDataPath = FNSclass_setLocalDataPath(varargin)
% function LocalDataPath = setLocalDataPath(varargin)
% Return the path to the root directory and add paths in this repo
%
% input:
%   personalDataPath: optional, set to 1 if adding personalDataPath
%
% when adding personalDataPath, the following function should be in the
% root of this repo:
%
% function localDataPath = personalDataPath()
%     'localDataPath = [/my/path/to/data];
%
%
% dhermes, 2020, Multimodal Neuroimaging Lab
% dvanblooijs, 2020, University Medical Center Utrecht, the Netherlands

if isempty(varargin)
    rootPath = which('setLocalDataPath');
    RepoPath = fileparts(rootPath);
    
    % add path to functions
    addpath(genpath(RepoPath));
    
    % add localDataPath default
    myDataPath = fullfile(RepoPath,'data');
    
elseif ~isempty(varargin)
   
    % add path to data

    if varargin{1}==1 && exist('FNSclass_personalDataPath','file')

        myDataPath = FNSclass_personalDataPath();

    elseif varargin{1}==1 && ~exist('FNSclass_personalDataPath','file')

        sprintf(['add FNSclass_personalDataPath function to add your localDataPath:\n'...
            '\n'...
            'function localDataPath = FNSclass_personalDataPath()\n'...
            'myDataPath(1).proj_dirinput = [/my/path/to/data];\n'...
            'myDataPath(1).proj_diroutput = [/my/path/to/output];\n'...
            '\n'...
            'this function is ignored in .gitignore'])
        return
    end
    
end

return


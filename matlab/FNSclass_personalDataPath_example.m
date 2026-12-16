function myDataPath = FNSclass_personalDataPath_example(varargin)

% This function contains local data path, and is ignored in .gitignore. 

% \\\
% ATTENTION: THIS FUNCTION IS AN EXAMPLE!!
% \\\

%  You should make your own FNSclass_personalDataPath.m where you fill in
%  the correct repositories. This FNSclass_personalDataPath.m is ignored in
%  .gitignore and should NEVER be visible online! Only
%  FNSclass_personalDataPath_example.m should be visible online. 

myDataPath(1).proj_dirinput = '/folder/to/copies/trc-files/temp_ecog/';
myDataPath(2).proj_dirinput = '/folder/with/bidsfiles/EEG/';
myDataPath(1).proj_diroutput = '/folder/with/bidsfiles/EEG/';
myDataPath(2).proj_diroutput = '/folder/with/bidsfiles/project_EEG/'; % optional: this could remain empty

fieldtrip_folder  = '/folder/with/fieldtrip/';
% copy the private folder in fieldtrip to somewhere else
fieldtrip_private = '/folder/with/fieldtrip_private/';

jsonlab_folder    = '/folder/with/jsonlab/';
addpath(fieldtrip_folder)
addpath(fieldtrip_private)
addpath(jsonlab_folder)
ft_defaults  
    
end

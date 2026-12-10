function Model = LoadModelJson(Filename)
%
% Model = LoadModelJson(Filename)
%
% Reads the model specification in the JSON file <Filename>.json into the struct Model.
% This is used by the SamSrf GUI but you could also use this to save your model
% without relying on binary Matlab format.
%
% Internally converts Matlab strings back into character arrays, and also
% converts the string containing the functions into function handles.
% But you need not worry about this.
%
% Note: This function only works from Matlab R2023b onwards! 
%       (Although you earlier versions allowed you to save XML files 
%        so you could changes it to that instead)
%
% 08/09/2024 - Written (DSS)
% 11/09/2024 - Added note about backwards compatibility (DSS)
% 07/10/2025 - Fixed issue with not reading pRF function correctly (DSS)
% 09/12/2026 - Fixed bug when Hrf is set to "Inf" (DSS)
%

% Read as a file
Model = readstruct([Filename '.json']);

% In case concurrent HRF fit is used
if isfield(Model, 'Hrf') && strcmpi(Model.Hrf, 'Inf')
    Model.Hrf = Inf;
end

% Convert function back from char array
if isfield(Model, 'Prf_Function') && isstring(Model.Prf_Function)
    Model.Prf_Function = str2func(Model.Prf_Function);
end

% Convert seed-parameter function back from char array
if isfield(Model, 'SeedPar_Function') 
    Model.SeedPar_Function = str2func(Model.SeedPar_Function);
end

% Convert parameter names back from strings
if isfield(Model, 'Param_Names')
    Model.Param_Names = cellstr(Model.Param_Names);
end

% Convert any strings into character arrays
Fs = fieldnames(Model);
for i = 1:length(Fs)
    if isstring(Model.(Fs{i}))
        Model.(Fs{i}) = char(Model.(Fs{i}));
    end
end
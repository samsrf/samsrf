function MatFiles = samsrf_webapp2srf(InDir, SurfDir, Opts)
%
% MatFiles = samsrf_webapp2srf(InDir, SurfDir, ['Overwrite', false], ['Bilateral', false])
%
% Converts the GIfTI maps written by the samsrf command line (the standalone
% port from webapps.neurodesk.org/samsrf) into SamSrf map files: the same
% <hemi>_<Model.Name>.mat, with variables Model and Srf, that samsrf_fit_prf
% saves in MATLAB. They can then be used with DisplayMaps, samsrf_surf,
% samsrf_expand_srf and the other SamSrf tools.
%
% THIS FUNCTION HAS NOT BEEN FULLY TESTED FOR ALL POSSIBLE CIRCUMSTANCES!
% PLEASE CHECK YOUR DATA! YOU MAY NEED TO ADAPT THIS CODE IF THERE IS AN ERROR!
%
%   InDir:      A folder of samsrf maps (contains *_provenance.json), or any
%               folder above them. Every maps folder below it is converted.
%   SurfDir:    The subject's FreeSurfer surf folder (with lh.white, lh.pial,
%               lh.inflated, lh.sphere, lh.curv, lh.area, lh.thickness; same for rh).
%               It may contain {sub}: this becomes the name of the folder two
%               levels above each maps folder, i.e. the subject in the layout
%               run_samsrf_batch.py writes:  <out_dir>/<sub>/<condition>/hemi-L/
%
% Options (name-value):
%   'Overwrite' true/false  Redo .mat files that already exist (default false).
%   'Bilateral' true/false  Also combine each lh/rh pair into one bilateral Srf
%                           with samsrf_bilat_srf (default false). Saved as
%                           <out_dir>/<sub>/bi_<Model.Name>.mat
%
%   MatFiles:   Cell array with the .mat files written.
%
% The hemisphere .mat files are saved next to their GIfTIs, e.g.
%   .../sub-01/Bars/hemi-L/lh_pRF_Gaussian_Bars.mat
%   .../sub-01/bi_pRF_Gaussian_Bars.mat                  (with 'Bilateral')
%
% What you get:
%   Srf.Data / Srf.Values  every map, in samsrf's row order (nR^2, x0, y0, Sigma,
%                          Beta, Baseline, Noise Ceiling, R^2 ...), 32 bit
%   Srf.Roi                the fitted ROI's vertices, if the fit used --roi
%                          (Srf.Data then only holds those vertices)
%   Srf anatomy fields     Vertices, Pial, Inflated, Sphere, Faces, Normals,
%                          Curvature, Area, Thickness (read from SurfDir)
%   Srf.Functional         pRF function name, e.g. 'prf_gaussian_rf', as samsrf_fit_prf
%                          sets it for pRF maps (the input runs are in
%                          Srf.Provenance.inputs)
%   Srf.Version            SamSrf version the samsrf port follows (from the
%                          provenance "exportConvention", e.g. samsrf-10.4 -> 10.4)
%                          (kept numeric: DisplayMaps etc. compare it, e.g. < 6)
%   Srf.Software           which program fitted the maps: tool, version, core,
%                          analysis, source (SamSrf commit), export convention
%   Srf.Provenance         the whole provenance file (bilateral: .lh and .rh),
%   Srf.Hemisphere, Srf.Structural (surf folder), Srf.Cortex_Steps (NaN),
%   Srf.Rule ('mri_vol2surf')
%   Model                  the model the fit used (from the provenance file)
%
% Files contain only Model and Srf.
% Not included: Srf.Y (observed time courses) and Srf.X (predictions). The
% command line does not export them, so tools that plot fitted time courses
% will not work on these files. All map displays and calculations do.
%
% Needs SamSrf and SPM12 (for gifti) on the MATLAB path.
%
% Examples:
%   addpath(genpath('C:/path/to/SamSrfX'));
%   addpath('C:/path/to/spm12');
%   
% one maps folder
%   samsrf_webapp2srf('D:/MyStudy/samsrf/sub-01/Bars/hemi-L', 'D:/MyStudy/freesurfer/sub-01/surf');
%   
% everything, all subjects, plus bilateral files
%   samsrf_webapp2srf('D:/MyStudy/samsrf', 'D:/MyStudy/freesurfer/{sub}/surf', 'Bilateral', true);
%
% 07/12/2026 - Written (EA)
% 08/12/2026 - Adapted for integration in SamSrf (DSS)
%


arguments
    InDir {mustBeTextScalar}
    SurfDir {mustBeTextScalar}
    Opts.Overwrite (1,1) logical = false
    Opts.Bilateral (1,1) logical = false
end
InDir = char(InDir);
SurfDir = char(SurfDir);

if ~exist('samsrf_compress_srf', 'file') || ~exist('fs_read_surf', 'file')
    error(['SamSrf is not on the MATLAB path. Add it first, e.g.' newline ...
           '  addpath(genpath(''C:/path/to/SamSrfX''))']);
end
if isempty(which('gifti'))
    error(['SPM12 (gifti) is not on the MATLAB path. Add it first, e.g.' newline ...
           '  addpath(''C:/path/to/spm12'')']);
end
if ~isfolder(InDir)
    error('Folder not found: %s', InDir);
end

%% Find every samsrf maps folder (marked by its provenance file)
Prov = dir(fullfile(InDir, '**', '*_provenance.json'));
if isempty(Prov)
    error('No *_provenance.json (samsrf output) found in or below %s', InDir);
end
fprintf('Found %d samsrf map set(s) in %s\n', numel(Prov), InDir);

%% Hemisphere files
MatFiles = {};
HemiMat = cell(numel(Prov), 1);   % .mat of each map set, if it exists after this step
for i = 1:numel(Prov)
    MapDir = Prov(i).folder;
    Prefix = erase(Prov(i).name, '_provenance.json');   % e.g. lh_pRF_Gaussian_Bars
    MatFile = fullfile(MapDir, [Prefix '.mat']);
    fprintf('\n[%d/%d] %s\n', i, numel(Prov), fullfile(MapDir, Prefix));
    if isfile(MatFile) && ~Opts.Overwrite
        fprintf('  SKIP: %s.mat already exists (use ''Overwrite'', true to redo)\n', Prefix);
        HemiMat{i} = MatFile;
        continue
    end
    try
        convert_one(MapDir, Prefix, fill_sub(SurfDir, MapDir), MatFile);
        MatFiles{end+1, 1} = MatFile; %#ok<AGROW>
        HemiMat{i} = MatFile;
    catch err
        fprintf(2, '  FAILED: %s\n', err.message);
    end
end

%% Bilateral files: pair lh_X with rh_X in the same condition folder
if Opts.Bilateral
    fprintf('\nCombining hemispheres...\n');
    for i = 1:numel(Prov)
        Prefix = erase(Prov(i).name, '_provenance.json');
        if ~startsWith(Prefix, 'lh_') || isempty(HemiMat{i})
            continue
        end
        CondDir = fileparts(Prov(i).folder);
        Name = Prefix(4:end);                            % e.g. pRF_Gaussian_Bars
        j = find(strcmp({Prov.name}, ['rh_' Name '_provenance.json']) & ...
                 strcmp(cellfun(@fileparts, {Prov.folder}, 'UniformOutput', false), CondDir), 1);
        BiFile = fullfile(fileparts(CondDir), ['bi_' Name '.mat']);   % in the subject folder
        if isempty(j) || isempty(HemiMat{j})
            fprintf(2, '  FAILED: no right hemisphere for %s\n', fullfile(CondDir, Prefix));
            continue
        end
        if isfile(BiFile) && ~Opts.Overwrite
            fprintf('  SKIP: %s already exists\n', BiFile);
            continue
        end
        try
            combine_hemis(HemiMat{i}, HemiMat{j}, BiFile);
            MatFiles{end+1, 1} = BiFile; %#ok<AGROW>
        catch err
            fprintf(2, '  FAILED: %s: %s\n', BiFile, err.message);
        end
    end
end
fprintf('\nDone: wrote %d .mat file(s).\n', numel(MatFiles));


%% ------------------------------------------------------------------------
function convert_one(MapDir, Prefix, SurfDir, MatFile)
% Builds Model and Srf for one maps folder and saves them

P = jsondecode(fileread(fullfile(MapDir, [Prefix '_provenance.json'])));
if ~strcmp(P.analysis, 'prf')
    warning('This is a "%s" analysis; Srf is built the same way, but check the result.', P.analysis);
end
Hemi = P.options.hemisphere;   % lh or rh
Maps = cellstr(P.maps);        % row names, in samsrf's (= SamSrf's) order

%% Map data: one GIfTI per row of Srf.Data
for r = 1:numel(Maps)
    GiiFile = fullfile(MapDir, [Prefix '_' strrep(lower(Maps{r}), ' ', '_') '.gii']);
    if ~isfile(GiiFile)
        error('Map file not found: %s', GiiFile);
    end
    G = gifti(GiiFile);
    Row = double(G.cdata(:))';
    if r == 1
        Data = zeros(numel(Maps), numel(Row));
    elseif numel(Row) ~= size(Data, 2)
        error('%s has %d vertices, the other maps %d', GiiFile, numel(Row), size(Data, 2));
    end
    Data(r, :) = Row;
end
nVx = size(Data, 2);
fprintf('  %d maps x %d vertices: %s\n', numel(Maps), nVx, strjoin(Maps, ', '));

%% Model
Model = model_from_json(P.model);

%% Inputs listed in the provenance file
Inputs = struct;
if isfield(P, 'inputs')
    Inputs = P.inputs;
    if iscell(Inputs), Inputs = [Inputs{:}]; end
end
Roles = {Inputs.role};
fprintf('  %d input run(s)\n', nnz(strcmp(Roles, 'run')));

%% pRF function name
if isfield(P.model, 'Prf_Function')
    PrfFcnName = prf_function_name(P.model.Prf_Function);   % -> 'prf_gaussian_rf'
else
    PrfFcnName = 'Undefined'; % Not all algorithms have pRF functions
end

%% SamSrf version the port follows (exportConvention 'samsrf-10.4' -> 10.4)
SrfVersion = samsrf_version;
if isfield(P, 'exportConvention')
    v = str2double(regexp(char(P.exportConvention), '[\d.]+$', 'match', 'once'));
    if ~isnan(v), SrfVersion = v; end
end

%% Software that produced the maps, e.g.
% 'samsrf 0.3.20261109 (core 0.1.0), prf analysis; SamSrf (...), commit 41ed1e96,
%  ported to Rust and WebAssembly; export convention samsrf-10.4'
Software = sprintf('%s %s (core %s), %s analysis; %s; export convention %s', ...
    prov_field(P, 'tool'), prov_field(P, 'version'), prov_field(P, 'core'), ...
    prov_field(P, 'analysis'), prov_field(P, 'source'), prov_field(P, 'exportConvention'));
fprintf('  %s\n', Software);

%% Anatomy
HemSurf = fullfile(SurfDir, Hemi);
[V0, F] = fs_read_surf([HemSurf '.white']);
if size(V0, 1) ~= nVx
    error('%s.white has %d vertices but the maps have %d: wrong subject or surf folder?', ...
          HemSurf, size(V0, 1), nVx);
end
Pi = fs_read_surf([HemSurf '.pial']);
In = fs_read_surf([HemSurf '.inflated']);
Sp = fs_read_surf([HemSurf '.sphere']);
Cv = fs_read_curv([HemSurf '.curv']);
Ar = fs_read_curv([HemSurf '.area']);
Th = fs_read_curv([HemSurf '.thickness']);

%% Srf structure
Srf = struct;
Srf.Version = SrfVersion;
Srf.Structural = regexprep(SurfDir, '[\\/]+$', '');   % surf folder
Srf.Functional = PrfFcnName;                          % pRF function name
Srf.Hemisphere = Hemi;
Srf.Cortex_Steps = NaN;                               
Srf.Vertices = V0;
Srf.Pial = Pi;
Srf.Inflated = In;
Srf.Sphere = Sp;
Srf.Faces = F;
Srf.Normals = Pi - V0;
Srf.Curvature = Cv';
Srf.Area = Ar';
Srf.Thickness = Th';
Srf.Data = Data;
Srf.Values = Maps(:);
Srf.Rule = 'WebApp2Srf';   % surface projection rule
Srf.Software = Software;     % which program fitted the maps (Srf.Version stays numeric for SamSrf)
Srf.Provenance = P;          % the full provenance file: tool, inputs + checksums, options, model ...

%% ROI: keep only the fitted vertices
RoiFile = '';
IsRoi = strcmp(Roles, 'roi');
if any(IsRoi), RoiFile = Inputs(find(IsRoi, 1)).name; end
if isempty(RoiFile)
    fprintf('  No ROI: whole hemisphere fit\n');
    Srf = samsrf_32bit_srf(Srf);
elseif isfile(RoiFile)
    Mver = samsrf_loadlabel(erase(RoiFile, '.label'));
    fprintf('  ROI: %s (%d vertices)\n', RoiFile, numel(Mver));
    Srf = samsrf_compress_srf(Srf, Mver);
else
    warning(['ROI file used for the fit not found: %s' newline ...
             'Saving the full hemisphere instead (maps are 0 outside the ROI).'], RoiFile);
    Srf = samsrf_32bit_srf(Srf);
end

%% Save
save(MatFile, 'Model', 'Srf', '-v7.3');
fprintf('  Saved %s\n', MatFile);


%% ------------------------------------------------------------------------
function combine_hemis(LFile, RFile, BiFile)
% Bilateral Srf from an lh and rh map file, with SamSrf's samsrf_bilat_srf
L = load(LFile);
R = load(RFile);
if ~isequal(L.Srf.Values, R.Srf.Values)
    error('lh and rh have different maps (Srf.Values)');
end
if ~strcmp(L.Model.Name, R.Model.Name)
    warning('lh and rh model names differ (%s / %s); using the lh model', L.Model.Name, R.Model.Name);
end
LRoi = []; RRoi = [];
if isfield(L.Srf, 'Roi'), LRoi = L.Srf.Roi(:); end
if isfield(R.Srf, 'Roi'), RRoi = R.Srf.Roi(:); end

Srf = samsrf_bilat_srf(L.Srf, R.Srf);   % expands both; lh first, rh vertices + Nvert_Lhem
if isfield(L.Srf, 'Provenance') && isfield(R.Srf, 'Provenance')
    Srf.Provenance = struct('lh', L.Srf.Provenance, 'rh', R.Srf.Provenance);
end
if isfield(L.Srf, 'Software') && isfield(R.Srf, 'Software') && ~strcmp(L.Srf.Software, R.Srf.Software)
    Srf.Software = sprintf('lh: %s | rh: %s', L.Srf.Software, R.Srf.Software);
end

% Keep the fitted vertices of both hemispheres, as for the hemisphere files
if ~isempty(LRoi) && ~isempty(RRoi)
    Srf = samsrf_compress_srf(Srf, [LRoi; RRoi + Srf.Nvert_Lhem]);
else
    Srf = samsrf_32bit_srf(Srf);
end
Model = L.Model;
save(BiFile, 'Model', 'Srf', '-v7.3');
fprintf('  Saved %s\n', BiFile);


%% ------------------------------------------------------------------------
function Model = model_from_json(M)
% Model struct as SamSrf uses it (cf. LoadModelJson)
Model = M;
Fs = fieldnames(Model);
for k = 1:numel(Fs)
    v = Model.(Fs{k});
    if isstring(v), v = char(v); end
    if isnumeric(v) || islogical(v)
        if iscolumn(v) && numel(v) > 1, v = v'; end   % jsondecode gives columns; SamSrf uses rows
    end
    Model.(Fs{k}) = v;
end
if isfield(Model, 'Prf_Function') && ischar(Model.Prf_Function)
    Model.Prf_Function = str2func(Model.Prf_Function);
end
if isfield(Model, 'SeedPar_Function') && ischar(Model.SeedPar_Function)
    Model.SeedPar_Function = str2func(Model.SeedPar_Function);
end
if isfield(Model, 'Param_Names')
    Model.Param_Names = cellstr(Model.Param_Names)';
end


%% ------------------------------------------------------------------------
function Name = prf_function_name(PrfFunction)
% Function name inside a Model.Prf_Function:
% '@(P,ApWidth) prf_gaussian_rf(P(1), P(2), P(3), ApWidth)' -> 'prf_gaussian_rf'
if isa(PrfFunction, 'function_handle')
    PrfFunction = func2str(PrfFunction);
end
Name = char(PrfFunction);
bc = strfind(Name, ')');
bo = strfind(Name, '(');
if numel(bo) >= 2 && ~isempty(bc)
    Name = strtrim(Name(bc(1)+1:bo(2)-1));
end


%% ------------------------------------------------------------------------
function s = prov_field(P, Name)
% Text of a provenance field, '?' if it is missing
if isfield(P, Name) && ~isempty(P.(Name))
    s = char(string(P.(Name)));
else
    s = '?';
end


%% ------------------------------------------------------------------------
function d = fill_sub(Pattern, MapDir)
% Replaces {sub} with the folder two levels above MapDir (<sub>/<condition>/hemi-L)
d = Pattern;
if contains(Pattern, '{sub}')
    [Up1, ~] = fileparts(MapDir);   % .../<sub>/<condition>
    [Up2, ~] = fileparts(Up1);      % .../<sub>
    [~, Sub] = fileparts(Up2);
    d = strrep(Pattern, '{sub}', Sub);
end
if ~isfolder(d)
    error('Surf folder not found: %s', d);
end

function BilatFreeSurfer(SurfPath)
%
% BilatFreeSurfer(SurfPath)
%
% This tool uses FreeSurfer's Matlab functions to save out the basic anatomy 
% data in the surf folder SurfPath as bilateral files. These can be used in
% combination with bilateral GII files for SamSrf analysis (especially
% useful in the WebApp). We do not recommend using these bilateral files in
% FreeSurfer as we have no idea what it will do...
%
% 08/12/2026 - Written (DSS)

hf = pwd;
cd(SurfPath);
samsrf_newline;
samsrf_disp(['Combining hemispheres in: ' SurfPath]);

%% Bilateral vectors
Vert = []; Face = [];
Pial = []; Infl = []; Sphr = [];
Curv = []; Area = []; Thkn = [];

%% Loop thru hemispheres
for h = 'lr'
    % Load anatomy surfaces
    [V,F] = fs_read_surf([h 'h.white']); % Grey-white surface
    P = fs_read_surf([h 'h.pial']); % Pial surface
    I = fs_read_surf([h 'h.inflated']); % Inflated surface
    S = fs_read_surf([h 'h.sphere']); % Spherical surface
    C = fs_read_curv([h 'h.curv']); % Cortical curvature 
    A = fs_read_curv([h 'h.area']); % Cortical surface area
    T = fs_read_curv([h 'h.thickness']); % Cortical thickness

    % Shift all non-white surfaces 
    if h == 'l'
        P(:,1) = P(:,1) - 3;
        I(:,1) = I(:,1) - 50;
        S(:,1) = S(:,1) - 105;
    elseif h == 'r'
        P(:,1) = P(:,1) + 3;
        I(:,1) = I(:,1) + 50;
        S(:,1) = S(:,1) + 105;
    end

    % Concatenate
    Face = [Face; F + (h=='r')*size(Vert,1)]; % Right hemisphere indeces must be increased!
    Vert = [Vert; V]; % White
    Pial = [Pial; P]; % Pial
    Infl = [Infl; I]; % Inflated
    Sphr = [Sphr; S]; % Sphere
    Curv = [Curv; C]; % Curvature
    Area = [Area; A]; % Surface area
    Thkn = [Thkn; T]; % Cortical thickness
end

%% Save bilateral files
fs_write_surf('bi.white', Vert, Face);
fs_write_surf('bi.pial', Pial, Face);
fs_write_surf('bi.inflated', Infl, Face);
fs_write_surf('bi.sphere', Sphr, Face);
fs_write_curv('bi.curv', Curv, size(Face,1));
fs_write_curv('bi.area', Area, size(Face,1));
fs_write_curv('bi.thickness', Thkn, size(Face,1));
samsrf_disp('Saved bilateral surface files.');
samsrf_newline;

cd(hf);

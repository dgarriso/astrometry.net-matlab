function addAstrometryPaths()
% addAstrometryPaths  Put the astrometry.net MATLAB port on the path.
%
%   addAstrometryPaths() adds the port's folder (the one this file is
%   in) and its extractor, solver, plots and common subfolders to the
%   MATLAB path. Run it once per MATLAB session, before calling any of
%   the four public functions:
%     - solveImage (the port's folder)
%     - extractStars (extractor)
%     - solveField (solver)
%     - createPlots (plots)
%   Each of them can then be used on its own. The path is changed for
%   the current session only; use savepath to keep it. Once after
%   installing, also save where the index files are with
%   astrometrySettings.
%
%   Syntax
%     addAstrometryPaths()
%
%   Example
%     cd astrometry-matlab      % your install directory
%     addAstrometryPaths
%     results = solveImage("astroImages/image.jpg", ...
%         OutputDirectory=fullfile(tempdir, "image"), CreatePlots=true);
%
%   See also solveImage, extractStars, solveField, createPlots,
%   astrometrySettings, addpath, savepath.

portRoot = fileparts(mfilename("fullpath"));
subfolders = fullfile(portRoot, ["extractor", "solver", "plots", "common"]);
addpath(portRoot, subfolders{:});
end

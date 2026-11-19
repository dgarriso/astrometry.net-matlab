function [pngFileNames, objects] = createPlots(imageFileName, axyFileName, opts)
% createPlots  Plot a solved field as astrometry.net's solve-field does.
%
%   createPlots draws the three plots astrometry.net's solve-field makes
%   after a field solves, each over a copy of the image:
%     - "<axy name>-objs.png" (plotObjs): the extracted stars, the 50
%       brightest as larger red circles and the next 150 as smaller
%       ones.
%     - "<axy name>-indx.png" (plotIndx): the 200 brightest extracted
%       stars in red, the catalog stars of the solution in green, and
%       the quad that produced the match as a green polygon.
%     - "<axy name>-ngc.png" (plotNgc): the constellations, named
%       bright stars and NGC/IC objects in the field, labeled.
%   The solution files are found next to the .axy under solve-field's
%   names ("<axy name>.wcs", "<axy name>.rdls" and
%   "<axy name>.match"), unless they are given explicitly.
%
%   Syntax
%     [pngFileNames, objects] = createPlots(imageFileName, axyFileName)
%     [pngFileNames, objects] = createPlots(imageFileName, axyFileName,
%         Name=Value)
%
%   [pngFileNames, objects] = createPlots(imageFileName, axyFileName)
%   draws the three plots next to the .axy and returns their names and
%   the list of objects in the field.
%
%   [pngFileNames, objects] = createPlots(imageFileName, axyFileName,
%   Name=Value) also sets any of the optional arguments below.
%
%   Example
%     [pngs, objects] = createPlots("astroImages/image.jpg", ...
%         "astroImages/image.axy", OutputDirectory=tempdir);
%
%   Input Arguments
%     imageFileName - The solved image
%       string scalar | character vector
%       Path to the JPEG, PNG, TIFF, raw or FITS image the stars were
%       extracted from. Any but a FITS image is shown 8 bits deep, as
%       astrometry.net's solve-field shows it; a FITS image by its first
%       plane, scaled so the 25th percentile is black and the 95th
%       white. Required.
%     axyFileName - The star list
%       string scalar | character vector
%       Path to the .axy file the field was solved from, as written by
%       extractStars (or by astrometry.net's solve-field). Required.
%
%   Name-Value Arguments
%     OutputDirectory - Folder for the PNG files
%       "" (default) | string scalar | character vector
%       "" means the .axy file's folder.
%     ConsoleOutput - Print what astrometry.net's solve-field prints
%       false (default, print nothing) | true
%       true prints the lines astrometry.net's solve-field prints while
%       plotting ("Creating index object overlay plot...", "Creating
%       annotation plot...") and its "Your field contains:" list.
%     WcsFile - The .wcs solution file
%       "" (default) | string scalar | character vector
%       "" means "<axy name>.wcs" next to the .axy.
%     RdlsFile - The .rdls file of catalog stars
%       "" (default) | string scalar | character vector
%       "" means "<axy name>.rdls" next to the .axy.
%     MatchFile - The .match file
%       "" (default) | string scalar | character vector
%       "" means "<axy name>.match" next to the .axy. The quad of its
%       first match is drawn.
%
%   Output Arguments
%     pngFileNames - The PNG files written
%       struct with fields objsPlot, indxPlot and ngcPlot, each the
%       path of that plot as a string.
%     objects - The objects in the field
%       string array
%       The constellations, named stars and NGC/IC objects in the field,
%       one per element: the lines astrometry.net's solve-field prints
%       under "Your field contains:".
%
%   Errors
%     imageToPnm:unsupportedTiff    The TIFF is of a kind not
%                                   supported (see extractStars).
%     Argument validation errors (both files must exist), and errors
%     from reading the image or the solution files, are passed through
%     unchanged.
%
%   Algorithm
%     Not part of PlateSolvingAlgorithm.md: the plots only display a
%     solution that has already been found.
%
%   Porting Notes
%     Ports the following from astrometry.net 0.97:
%       - plot_source_overlay, plot_index_overlay and plot_annotations
%         (solver/solve-field.c), which run the programs below
%       - plotxy (plot/plotxy.c) and plotquad (plot/plotquad.c)
%       - plot-constellations (plot/plot-constellations.c), with its
%         catalogs stored in plots/catalogs
%       - the conversion of the image to a background (image2pnm and
%         an-fitstopnm)
%
%     The ported code attempts to produce plots that look the same as
%     those of astrometry.net's solve-field. They are drawn with MATLAB
%     graphics, not cairo, so they are not pixel-identical.
%
%     Plot options of astrometry.net's solve-field that are not supported:
%       - --plot-scale: the plots are always full size
%       - --plot-bg: the image itself is always the background
%
%     The labels of the -ngc plot use Noto Sans Bold, the font
%     plot-constellations ends up with on a typical Linux system. If it
%     is not installed, MATLAB substitutes another font.
%
%     solve-field projects the .rdls through the .wcs into an
%     "<axy name>-indx.xyls" file for plotxy; plotIndx does that
%     projection in memory and writes no .xyls file.
%
%   See also plotObjs, plotIndx, plotNgc, solveImage.

arguments
    imageFileName (1,1) string {mustBeFile}
    axyFileName (1,1) string {mustBeFile}
    opts.WcsFile (1,1) string = ""
    opts.RdlsFile (1,1) string = ""
    opts.MatchFile (1,1) string = ""
    opts.OutputDirectory (1,1) string = ""
    opts.ConsoleOutput (1,1) logical = false
end

[axyFolder, baseName] = fileparts(axyFileName);
solutionBase = fullfile(axyFolder, baseName);
if opts.WcsFile == ""
    opts.WcsFile = solutionBase + ".wcs";
end
if opts.RdlsFile == ""
    opts.RdlsFile = solutionBase + ".rdls";
end
if opts.MatchFile == ""
    opts.MatchFile = solutionBase + ".match";
end
if opts.OutputDirectory == ""
    opts.OutputDirectory = axyFolder;
end
pngBase = fullfile(opts.OutputDirectory, baseName);

pngFileNames.objsPlot = plotObjs(imageFileName, axyFileName, OutputFile=pngBase + "-objs.png");
if opts.ConsoleOutput
    fprintf("Creating index object overlay plot...\n");
end
pngFileNames.indxPlot = plotIndx(imageFileName, axyFileName, opts.RdlsFile, opts.WcsFile, ...
    opts.MatchFile, OutputFile=pngBase + "-indx.png");
if opts.ConsoleOutput
    fprintf("Creating annotation plot...\n");
end
[pngFileNames.ngcPlot, objects] = plotNgc(imageFileName, opts.WcsFile, OutputFile=pngBase + "-ngc.png");
% As solve-field's plot_annotations prints them.
if opts.ConsoleOutput && ~isempty(objects) && strlength(objects(1)) > 0
    fprintf("Your field contains:\n");
    fprintf("  %s\n", objects);
end
end

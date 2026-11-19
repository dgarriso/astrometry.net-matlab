function pngFileName = plotObjs(imageFileName, axyFileName, opts)
% plotObjs  Draw solve-field's plot of the extracted stars.
%
%   plotObjs draws the extracted stars over a copy of the image, as
%   solve-field's "<axy name>-objs.png":
%     - the 50 brightest stars (the first 50 rows of the .axy) as red
%       circles of radius 5 pixels
%     - the next 150 stars (rows 51-200) as red circles of radius 3
%       pixels
%   All circles are 2 pixels wide. A circle centered more than its
%   radius outside the image is not drawn.
%
%   Syntax
%     pngFileName = plotObjs(imageFileName, axyFileName)
%     pngFileName = plotObjs(imageFileName, axyFileName,
%         OutputFile=pngFile)
%
%   pngFileName = plotObjs(imageFileName, axyFileName) draws the plot
%   next to the .axy as "<axy name>-objs.png" and returns its name.
%
%   pngFileName = plotObjs(imageFileName, axyFileName,
%   OutputFile=pngFile) writes the plot to pngFile instead.
%
%   Example
%     pngFileName = plotObjs("astroImages/image.jpg", ...
%         "astroImages/image.axy", ...
%         OutputFile=fullfile(tempdir, "image-objs.png"));
%
%   Input Arguments
%     imageFileName - The image the stars were extracted from
%       string scalar | character vector
%       Path to the JPEG, PNG, TIFF, raw or FITS image. Any but a FITS
%       image is shown 8 bits deep, as solve-field shows it; a FITS
%       image by its first plane, scaled so the 25th percentile is black
%       and the 95th white. Required.
%     axyFileName - The star list
%       string scalar | character vector
%       Path to the .axy file, as written by extractStars (or by
%       solve-field). Its X and Y columns are read; the stars must be
%       sorted brightest first, as both write them. Required.
%
%   Name-Value Arguments
%     OutputFile - The PNG file to write
%       "" (default) | string scalar | character vector
%       "" means "<axy name>-objs.png" next to the .axy, the name
%       solve-field gives it.
%
%   Output Arguments
%     pngFileName - The PNG file written
%       string scalar
%
%   Errors
%     imageToPnm:unsupportedTiff    The TIFF is of a kind not
%                                   supported (see extractStars).
%     plotHelpers:frameSize         MATLAB kept returning a captured
%                                   frame of the wrong size.
%     Argument validation errors (both files must exist), and errors
%     from reading the image or the .axy, are passed through unchanged.
%
%   Algorithm
%     Not part of PlateSolvingAlgorithm.md: the plot only displays
%     the extracted stars.
%
%   Porting Notes
%     Ports plot_source_overlay (solver/solve-field.c) of
%     astrometry.net 0.97, which runs plotxy (plot/plotxy-main.c)
%     twice, the second run drawing over the first one's output:
%       plotxy -I <image> -i <axy> -C red -w 2 -N 50 -x 1 -y 1 -P |
%       plotxy -i <axy> -I - -w 2 -r 3 -C red -n 50 -N 200 -x 1 -y 1
%
%     The ported code attempts to produce a plot that looks the same
%     as solve-field's. It is drawn with MATLAB graphics, not cairo, so
%     it is not pixel-identical.
%
%     Not ported:
%       - solve-field's --plot-scale and --plot-bg options
%       - the -X and -Y options (other names for the X and Y columns)
%
%   See also createPlots, plotIndx, plotNgc, extractStars.

arguments
    imageFileName (1,1) string {mustBeFile}
    axyFileName (1,1) string {mustBeFile}
    opts.OutputFile (1,1) string = ""
end

pngFileName = opts.OutputFile;
if pngFileName == ""
    [folder, base] = fileparts(axyFileName);
    pngFileName = fullfile(folder, base + "-objs.png");
end

rgb = plotHelpers.loadImage(imageFileName);
xy = plotHelpers.readColumns(axyFileName, ["X", "Y"]);
[fig, ax] = plotHelpers.canvas(size(rgb));
closer = onCleanup(@() close(fig));
n = numel(xy.X);
nBrightest = 50;
maxPlotted = 200;
brightMarkerSize = 5;
faintMarkerSize = 3;
markerColor = [1 0 0];
brightest = 1:min(nBrightest, n);
fainter = nBrightest+1:min(maxPlotted, n);
% The first plotxy run (-N 50, default radius) and the second (-n 50
% -N 200 -r 3).
plotHelpers.markers(ax, size(rgb), xy.X(brightest), xy.Y(brightest), brightMarkerSize, markerColor);
plotHelpers.markers(ax, size(rgb), xy.X(fainter), xy.Y(fainter), faintMarkerSize, markerColor);
imwrite(plotHelpers.compositeLayer(rgb, plotHelpers.renderLayer(fig)), pngFileName);
end

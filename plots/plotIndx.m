function pngFileName = plotIndx(imageFileName, axyFileName, rdlsFileName, wcsFileName, matchFileName, opts)
% plotIndx  Draw solve-field's plot of the matched catalog stars.
%
%   plotIndx draws the solution over a copy of the image, as
%   solve-field's "<axy name>-indx.png":
%     - the 200 brightest extracted stars (the first 200 rows of the
%       .axy) as red circles of radius 6 pixels
%     - every catalog star in the .rdls, projected onto the image
%       through the .wcs, as a green circle of radius 4 pixels
%     - the quad that produced the match (the first match in the
%       .match file) as a green polygon
%   All lines are 2 pixels wide. A circle centered more than its
%   radius outside the image is not drawn. A field solved by
%   verifying an existing WCS has no quad, and none is drawn.
%
%   Syntax
%     pngFileName = plotIndx(imageFileName, axyFileName, rdlsFileName,
%         wcsFileName, matchFileName)
%     pngFileName = plotIndx(imageFileName, axyFileName, rdlsFileName,
%         wcsFileName, matchFileName, OutputFile=pngFile)
%
%   pngFileName = plotIndx(imageFileName, axyFileName, rdlsFileName,
%   wcsFileName, matchFileName) draws the plot next to the .axy as
%   "<axy name>-indx.png" and returns its name.
%
%   pngFileName = plotIndx(imageFileName, axyFileName, rdlsFileName,
%   wcsFileName, matchFileName, OutputFile=pngFile) writes the plot to
%   pngFile instead.
%
%   Example
%     pngFileName = plotIndx("astroImages/image.jpg", ...
%         "astroImages/image.axy", "astroImages/image.rdls", ...
%         "astroImages/image.wcs", "astroImages/image.match", ...
%         OutputFile=fullfile(tempdir, "image-indx.png"));
%
%   Input Arguments
%     imageFileName - The solved image
%       string scalar | character vector
%       Path to the JPEG, PNG, TIFF, raw or FITS image the stars were
%       extracted from. Any but a FITS image is shown 8 bits deep, as
%       solve-field shows it; a FITS image by its first plane, scaled so
%       the 25th percentile is black and the 95th white. Required.
%     axyFileName - The star list
%       string scalar | character vector
%       Path to the .axy file the field was solved from, as written by
%       extractStars (or by solve-field). Required.
%     rdlsFileName - The catalog stars of the solution
%       string scalar | character vector
%       Path to the .rdls file written by solveField (or by
%       solve-field). Its RA and DEC columns are read. Required.
%     wcsFileName - The solution
%       string scalar | character vector
%       Path to the .wcs file (a TAN or TAN-SIP WCS) written by
%       solveField (or by solve-field). Required.
%     matchFileName - The match
%       string scalar | character vector
%       Path to the .match file written by solveField (or by
%       solve-field). Its first row's DIMQUADS and QUADPIX columns give
%       the quad. Required.
%
%   Name-Value Arguments
%     OutputFile - The PNG file to write
%       "" (default) | string scalar | character vector
%       "" means "<axy name>-indx.png" next to the .axy, the name
%       solve-field gives it.
%
%   Output Arguments
%     pngFileName - The PNG file written
%       string scalar
%
%   Errors
%     imageToPnm:unsupportedTiff          The TIFF is of a kind not
%                                         supported (see extractStars).
%     plotHelpers:unsupportedProjection   The .wcs is not a TAN (or
%                                         SIN) WCS.
%     plotHelpers:missingKeyword          The .wcs lacks a CRVAL,
%                                         CRPIX or CD keyword.
%     plotHelpers:frameSize               MATLAB kept returning a
%                                         captured frame of the wrong
%                                         size.
%     Argument validation errors (all five files must exist), and
%     errors from reading the image or the solution files, are passed
%     through unchanged.
%
%   Algorithm
%     Not part of PlateSolvingAlgorithm.md: the plot only displays a
%     solution that has already been found.
%
%   Porting Notes
%     Ports plot_index_overlay (solver/solve-field.c) of
%     astrometry.net 0.97, which runs two plotxy runs
%     (plot/plotxy-main.c) and plotquad (plot/plotquad.c), each
%     drawing over the previous one's output:
%       plotxy -I <image> -i <axy> -C red -w 2 -r 6 -N 200 -x 1 -y 1 -P |
%       plotxy -i <axy name>-indx.xyls -I - -w 2 -r 4 -C green
%           -x 1 -y 1 -P |
%       plotquad -I - -C green -w 2 -d <dimquads> <quad corners...>
%
%     The ported code attempts to produce a plot that looks the same
%     as solve-field's. It is drawn with MATLAB graphics, not cairo, so
%     it is not pixel-identical.
%
%     solve-field first projects the .rdls through the .wcs into
%     "<axy name>-indx.xyls" (wcs_rd2xy, util/wcs-rd2xy.c) for plotxy
%     to read. plotIndx does that projection in memory with
%     sipRadecToPixel and writes no .xyls file.
%
%     solve-field passes the quad corners to plotquad as text, with
%     %g (6 significant digits); plotIndx uses them at full precision.
%     The difference is at most 0.005 pixel for positions below 10000
%     (0.05 pixel above).
%
%     Not ported:
%       - solve-field's --plot-scale and --plot-bg options
%       - the -X and -Y options (other names for the X and Y columns)
%
%   See also createPlots, plotObjs, plotNgc, solveField.

arguments
    imageFileName (1,1) string {mustBeFile}
    axyFileName (1,1) string {mustBeFile}
    rdlsFileName (1,1) string {mustBeFile}
    wcsFileName (1,1) string {mustBeFile}
    matchFileName (1,1) string {mustBeFile}
    opts.OutputFile (1,1) string = ""
end

pngFileName = opts.OutputFile;
if pngFileName == ""
    [folder, base] = fileparts(axyFileName);
    pngFileName = fullfile(folder, base + "-indx.png");
end

rgb = plotHelpers.loadImage(imageFileName);
imageSize = size(rgb);
[fig, ax] = plotHelpers.canvas(imageSize);
closer = onCleanup(@() close(fig));

% Extracted stars: the first 200 rows of the .axy.
xy = plotHelpers.readColumns(axyFileName, ["X", "Y"]);
maxPlotted = 200;
markerSize = 6;
markerColor = [1 0 0];
n = min(maxPlotted, numel(xy.X));
plotHelpers.markers(ax, imageSize, xy.X(1:n), xy.Y(1:n), markerSize, markerColor);

% Catalog stars. wcs_rd2xy stores points on the far side of the sky as
% Inf, which plotxy's bounds check then skips.
radec = plotHelpers.readColumns(rdlsFileName, ["RA", "DEC"]);
sip = plotHelpers.readWcs(wcsFileName);
[starX, starY, ok] = sipRadecToPixel(sip, radec.RA, radec.DEC);
starX(~ok) = Inf;
starY(~ok) = Inf;
plotHelpers.markers(ax, imageSize, starX, starY, 4, [0 1 0]);

% The quad. A match found by verifying an existing WCS has no quad.
match = plotHelpers.readColumns(matchFileName, ["DIMQUADS", "QUADPIX"]);
nCorners = match.DIMQUADS(1);
if nCorners > 0
    quadXY = reshape(match.QUADPIX(1, 1:2*nCorners), 2, []).';
    plotQuad(ax, quadXY, [0 1 0], 2);
end

imwrite(plotHelpers.compositeLayer(rgb, plotHelpers.renderLayer(fig)), pngFileName);
end

function plotQuad(ax, quadXY, color, lineWidthPixels)
% plotQuad  Draw a quad as a closed polygon.
%   plotQuad(ax, quadXY, color, lineWidthPixels) draws the quad whose
%   corners are the rows of quadXY (FITS pixel positions) on axes ax.
%
%   Port of plotquad's drawing (plot/plotquad.c): sort the corners by
%   angle about their centroid, so the outline is convex, and stroke
%   the closed polygon with bevel joins. plotquad draws the positions
%   as raw cairo coordinates (no -x/-y offset), so they sit half a
%   pixel from the circle centers.
center = mean(quadXY, 1);
theta = atan2(quadXY(:, 2) - center(2), quadXY(:, 1) - center(1));
[~, order] = sort(theta);
corners = quadXY(order([1:end, 1]), :) + 0.5;
line(ax, corners(:, 1), corners(:, 2), Color=color, ...
    LineWidth=plotHelpers.pixelsToPoints(lineWidthPixels), LineJoin="chamfer");
end

function [pngFileName, objects] = plotNgc(imageFileName, wcsFileName, opts)
% plotNgc  Draw solve-field's plot of the named objects in the field.
%
%   plotNgc labels the constellations, named bright stars and NGC/IC
%   objects in the field over a copy of the image, as solve-field's
%   "<axy name>-ngc.png", and returns the list of them that
%   solve-field prints under "Your field contains:". It draws, in this
%   order:
%     - each constellation with at least 2 stick-figure stars inside
%       the image: a circle of radius 5 pixels on each of those stars,
%       the stick-figure lines (stopped 5 pixels short of each star,
%       whether or not their ends are inside the image), and the
%       constellation's name at the mean position of those stars
%     - each named bright star inside the image: a circle of radius 5
%       pixels, labeled "<name>" or "<common name> (<name>)"
%     - each NGC/IC object inside the image whose size is at least 2%
%       of the image's smaller side: a circle of the object's size,
%       labeled with all its names
%   The labels of stars and NGC/IC objects start 15 pixels to the
%   right of the object. Constellations and bright stars are colored
%   by the constellation whose boundary contains them, drawn at alpha
%   0.8; NGC/IC objects are white. Every circle has a black halo,
%   every label a 1-pixel black outline, and the shapes are cleared
%   from a box behind each label. Labels are moved inward to stay
%   inside the image.
%
%   Syntax
%     [pngFileName, objects] = plotNgc(imageFileName, wcsFileName)
%     [pngFileName, objects] = plotNgc(imageFileName, wcsFileName,
%         OutputFile=pngFile)
%
%   [pngFileName, objects] = plotNgc(imageFileName, wcsFileName) draws
%   the plot next to the .wcs as "<wcs name>-ngc.png" and returns its
%   name and the list of objects in the field.
%
%   [pngFileName, objects] = plotNgc(imageFileName, wcsFileName,
%   OutputFile=pngFile) writes the plot to pngFile instead.
%
%   Example
%     [pngFileName, objects] = plotNgc("astroImages/image.jpg", ...
%         "astroImages/image.wcs", ...
%         OutputFile=fullfile(tempdir, "image-ngc.png"));
%
%   Input Arguments
%     imageFileName - The solved image
%       string scalar | character vector
%       Path to the JPEG, PNG, TIFF, raw or FITS image. Any but a FITS
%       image is shown 8 bits deep, as solve-field shows it; a FITS
%       image by its first plane, scaled so the 25th percentile is black
%       and the 95th white. Required.
%     wcsFileName - The solution
%       string scalar | character vector
%       Path to the .wcs file (a TAN or TAN-SIP WCS) written by
%       solveField (or by solve-field). Required.
%
%   Name-Value Arguments
%     OutputFile - The PNG file to write
%       "" (default) | string scalar | character vector
%       "" means "<wcs name>-ngc.png" next to the .wcs. solve-field
%       names it after the .axy, which has the same name when both
%       are written by solveField.
%
%   Output Arguments
%     pngFileName - The PNG file written
%       string scalar
%     objects - The objects in the field
%       string column vector
%       One element per line plot-constellations prints, in its order:
%       "The constellation <long name> (<short name>)" or "Part of the
%       constellation ...", then "The star ...", then the NGC/IC
%       objects' names joined by " / ". Empty if the field contains
%       none of them.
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
%     Argument validation errors (both files must exist), and errors
%     from reading the image, the .wcs or the catalog files, are passed
%     through unchanged.
%
%   Algorithm
%     Not part of PlateSolvingAlgorithm.md: the plot only displays a
%     solution that has already been found.
%
%   Porting Notes
%     Ports plot-constellations (plot/plot-constellations.c) of
%     astrometry.net 0.97, as solve-field's plot_annotations
%     (solver/solve-field.c) runs it:
%       plot-constellations -w <wcs> -i <image> -N -B -C -o <png>
%     including:
%       - add_text (label placement, outline and clearing box)
%       - color_for_radec, with glibc's srand and rand
%       - constellation_containing
%         (catalogs/constellation-boundaries.c) and point_in_polygon
%         (util/mathutil.c)
%     The constellation, bright-star, boundary and NGC/IC catalogs
%     compiled into plot-constellations are stored in the catalogs
%     folder, one file per data source (made by
%     tools/buildPlotCatalogs.m; licenses in catalogs/README.md).
%
%     The ported code attempts to produce a plot that looks the same
%     as solve-field's, and the same list of objects. The plot is drawn
%     with MATLAB graphics, not cairo, so it is not pixel-identical.
%
%     The labels use Noto Sans Bold at 14 pixels. plot-constellations
%     asks cairo for "DejaVu Sans Mono Book" bold, which is not a real
%     family name, and fontconfig falls back to Noto Sans Bold on a
%     typical Linux system. If it is not installed, MATLAB substitutes
%     another font, and the label boxes follow that font.
%
%     As in plot-constellations, the plot is drawn on three layers that
%     are then composited over the image: the black halos, then the
%     colored shapes (both cleared behind the label boxes), then the
%     labels. MATLAB draws each layer; see plotHelpers.
%
%     Where labels overlap, all their outlines end up under all their
%     text; cairo draws each label's outline and text before the next
%     label.
%
%     Not ported:
%       - solve-field's --plot-scale and --plot-bg options
%       - plot-constellations options solve-field does not pass (HD
%         stars, JSON output, Messier-only, ...)
%
%   See also createPlots, plotObjs, plotIndx, solveField.

arguments
    imageFileName (1,1) string {mustBeFile}
    wcsFileName (1,1) string {mustBeFile}
    opts.OutputFile (1,1) string = ""
end

pngFileName = opts.OutputFile;
if pngFileName == ""
    [folder, base] = fileparts(wcsFileName);
    pngFileName = fullfile(folder, base + "-ngc.png");
end

catalogs = loadCatalogs();
rgb = plotHelpers.loadImage(imageFileName);
H = size(rgb, 1);
W = size(rgb, 2);
sip = plotHelpers.readWcs(wcsFileName);

% plot-constellations' settings (scale 1).
circleWidth = 2;        % cw: shape line width
haloWidth = 2;          % cairo's default line width, never changed on the halo layer
endGap = 5;             % endgap: gap at each end of a stick-figure line
starRadius = endGap;    % crad
labelOffset = 15;       % label_offset
ngcFraction = 0.02;     % ngc_fraction
font = struct("name", "Noto Sans", "weight", "bold", "size", 14);
fontAscent = 15;        % cairo_font_extents(...).ascent for that font
shapeAlpha = 0.8;       % alpha of the stick figures and star circles
labelShade = 0.8;       % labels are drawn at alpha 0.8 over their black outline

halos = zeros(0, 3);                    % [x y radius], cairo coordinates
shapes = struct("kind", {}, "xy", {}, "radius", {}, "rgba", {});
labels = struct("text", {}, "x", {}, "y", {}, "color", {}, "clampName", {});
objects = strings(0, 1);

inImage = @(x, y) x >= 0 & y >= 0 & x <= W & y <= H;

% ---- Constellations --------------------------------------------------
constellations = catalogs.constellations;
[starX, starY, starOk] = sipRadecToPixel(sip, constellations.starRa, constellations.starDec);
for c = 1:numel(constellations.shortName)
    starIds = unique(constellations.lines{c}(:));  % ascending, as il_insert_unique_ascending
    visibleIds = starIds(starOk(starIds) & inImage(starX(starIds), starY(starIds)));
    if numel(visibleIds) < 2
        continue
    end
    rgbColor = colorForRadec(constellations.starRa(visibleIds(1)), constellations.starDec(visibleIds(1)), ...
        catalogs.boundaries);
    rgba = [rgbColor, shapeAlpha];

    halos = [halos; starX(visibleIds), starY(visibleIds), repmat(starRadius + 1, numel(visibleIds), 1)]; %#ok<AGROW>
    shapes(end+1) = struct("kind", "circles", "xy", [starX(visibleIds), starY(visibleIds)], ...
        "radius", starRadius, "rgba", rgba); %#ok<AGROW>

    % Label at the mean of the in-image stars' unit vectors. The mean is
    % not renormalized before its Dec is taken as asin(z), as in C.
    xyz = mean(radecToXyz(constellations.starRa(visibleIds), constellations.starDec(visibleIds)), 1);
    [labelRa, labelDec] = xyzToRadec(xyz);
    [labelX, labelY, ok] = sipRadecToPixel(sip, labelRa, labelDec);
    if ~ok
        continue
    end
    if numel(visibleIds) == numel(starIds)
        objects(end+1) = sprintf("The constellation %s (%s)", ...
            constellations.longName(c), constellations.shortName(c)); %#ok<AGROW>
    else
        objects(end+1) = sprintf("Part of the constellation %s (%s)", ...
            constellations.longName(c), constellations.shortName(c)); %#ok<AGROW>
    end
    labels(end+1) = struct("text", constellations.longName(c), "x", labelX, "y", labelY, ...
        "color", labelShade*rgbColor, "clampName", constellations.shortName(c));   %#ok<AGROW>

    % Stick-figure lines, whether or not their ends are inside the image.
    pairs = constellations.lines{c};
    ok = starOk(pairs(:, 1)) & starOk(pairs(:, 2));
    lineStart = [starX(pairs(ok, 1)), starY(pairs(ok, 1))];
    lineEnd = [starX(pairs(ok, 2)), starY(pairs(ok, 2))];
    direction = lineEnd - lineStart;
    gapFraction = endGap./hypot(direction(:, 1), direction(:, 2));
    shapes(end+1) = struct("kind", "segments", ...
        "xy", [lineStart+direction.*gapFraction, lineStart+direction.*(1-gapFraction)], ...
        "radius", 0, "rgba", rgba); %#ok<AGROW>
end

% ---- Bright stars ----------------------------------------------------
brightStars = catalogs.brightStars;
[brightX, brightY, brightOk] = sipRadecToPixel(sip, brightStars.ra, brightStars.dec);
starDy = fontAscent*0.5;
for i = find(brightOk & inImage(brightX, brightY) & brightStars.name ~= "" & brightStars.commonName ~= "Maia").'
    if brightStars.commonName(i) ~= ""
        label = sprintf("%s (%s)", brightStars.commonName(i), brightStars.name(i));
    else
        label = brightStars.name(i);
    end
    objects(end+1) = "The star " + label; %#ok<AGROW>
    rgbColor = colorForRadec(brightStars.ra(i), brightStars.dec(i), catalogs.boundaries);
    labels(end+1) = struct("text", label, "x", brightX(i) + labelOffset, "y", brightY(i) + starDy, ...
        "color", labelShade*rgbColor, "clampName", "");   %#ok<AGROW>
    halos(end+1, :) = [brightX(i), brightY(i), starRadius+1];   %#ok<AGROW>
    shapes(end+1) = struct("kind", "circles", "xy", [brightX(i), brightY(i)], ...
        "radius", starRadius, "rgba", [rgbColor, shapeAlpha]); %#ok<AGROW>
end

% ---- NGC/IC objects --------------------------------------------------
ngc = catalogs.ngc;
arcsecPerDeg = 3600;
arcsecPerArcmin = 60;
pixelScale = arcsecPerDeg*sqrt(abs(det(sip.wcstan.cd)));     % sip_pixel_scale, arcsec/pixel
imageSizeArcmin = pixelScale*min(W, H)/arcsecPerArcmin;
shownIds = find(ngc.size >= imageSizeArcmin*ngcFraction);
ra = ngc.ra(shownIds);
dec = ngc.dec(shownIds);
[ngcX, ngcY, ngcOk] = sipRadecToPixel(sip, ra, dec);
% SIP distortion can fold objects from far outside the field into it, so
% the plain TAN position must also be within a 10% margin of the image.
[tanXY, tanOk] = projectXyzToPixelTan(radecToXyz(ra, dec), sip.wcstan);
nearMargin = 0.1;
nearImage = tanOk & tanXY(:, 1) >= -nearMargin*W & tanXY(:, 1) <= (1 + nearMargin)*W & ...
    tanXY(:, 2) >= -nearMargin*H & tanXY(:, 2) <= (1 + nearMargin)*H;
ngcNames = catalogs.ngcNames;
for k = find(ngcOk & inImage(ngcX, ngcY) & nearImage).'
    i = shownIds(k);
    prefix = "IC";
    if ngc.isNgc(i)
        prefix = "NGC";
    end
    otherNames = ngcNames.name(ngcNames.isNgc == ngc.isNgc(i) & ngcNames.id == ngc.id(i));
    label = strjoin([prefix+" "+ngc.id(i); otherNames], " / ");
    objects(end+1) = label; %#ok<AGROW>
    radius = ngc.size(i)*arcsecPerArcmin/pixelScale/2.0;
    halos(end+1, :) = [ngcX(k), ngcY(k), radius+1];   %#ok<AGROW>
    shapes(end+1) = struct("kind", "circles", "xy", [ngcX(k), ngcY(k)], ...
        "radius", radius, "rgba", [1 1 1 1]); %#ok<AGROW>
    labels(end+1) = struct("text", label, "x", ngcX(k) + labelOffset, "y", ngcY(k) + starDy, ...
        "color", [1 1 1], "clampName", ""); %#ok<AGROW>
end

% ---- Label placement (add_text) ---------------------------------------
[labels, boxes] = placeLabels(labels, font, W, H);

% ---- Draw the three layers and composite them -------------------------
[fig, ax] = plotHelpers.canvas([H W]);
closer = onCleanup(@() close(fig));
if ~isempty(halos)
    plotHelpers.circles(ax, halos(:, 1) + 0.5, halos(:, 2) + 0.5, halos(:, 3), [0 0 0], haloWidth);
end
haloLayer = plotHelpers.renderLayer(fig);

delete(ax.Children);
for shape = shapes
    if shape.kind == "circles"
        plotHelpers.circles(ax, shape.xy(:, 1) + 0.5, shape.xy(:, 2) + 0.5, shape.radius, shape.rgba, circleWidth);
    elseif ~isempty(shape.xy)
        n = size(shape.xy, 1);
        xs = [shape.xy(:, [1 3])+0.5, nan(n, 1)].';
        ys = [shape.xy(:, [2 4])+0.5, nan(n, 1)].';
        line(ax, xs(:), ys(:), Color=shape.rgba, LineWidth=plotHelpers.pixelsToPoints(circleWidth));
    end
end
shapeLayer = plotHelpers.renderLayer(fig);

delete(ax.Children);
for entry = labels
    drawLabel(ax, entry.text, entry.x, entry.y, entry.color, font);
end
textLayer = addTextOutline(plotHelpers.renderLayer(fig), H, W);

mask = labelMask(boxes, H, W);
plotImage = plotHelpers.compositeLayer(rgb, haloLayer, mask);
plotImage = plotHelpers.compositeLayer(plotImage, shapeLayer, mask);
plotImage = plotHelpers.compositeLayer(plotImage, textLayer, textLayer.alpha);
imwrite(plotImage, pngFileName);
objects = objects(:);
end

function catalogs = loadCatalogs()
% loadCatalogs  The catalogs in the catalogs folder, loaded once per
%   session.
%   catalogs = loadCatalogs() returns one struct with the variables of
%   the three catalog files (one per data source, each under its own
%   license; see catalogs/README.md): ngc and ngcNames
%   (openNgcCatalog.mat), brightStars and constellations
%   (stellariumCatalog.mat), boundaries (constellationBoundaries.mat).
persistent cached
if isempty(cached)
    catalogDir = fullfile(fileparts(mfilename("fullpath")), "catalogs");
    openNgc = load(fullfile(catalogDir, "openNgcCatalog.mat"), "ngc", "ngcNames");
    stellarium = load(fullfile(catalogDir, "stellariumCatalog.mat"), "brightStars", "constellations");
    boundaryFile = load(fullfile(catalogDir, "constellationBoundaries.mat"), "boundaries");
    cached.ngc = openNgc.ngc;
    cached.ngcNames = openNgc.ngcNames;
    cached.brightStars = stellarium.brightStars;
    cached.constellations = stellarium.constellations;
    cached.boundaries = boundaryFile.boundaries;
end
catalogs = cached;
end

function rgbColor = colorForRadec(ra, dec, boundaries)
% colorForRadec  The color plot-constellations gives a sky position.
%   rgbColor = colorForRadec(ra, dec, boundaries) is the 1x3 color for
%   RA,Dec (degrees).
%
%   Port of color_for_radec: srand(constellation number), then three
%   rand()s, each mapped to [127, 254]/255 and stored as float.
randomValues = plotHelpers.glibcRandom(constellationContaining(ra, dec, boundaries), 3);
rgbColor = double(single((mod(randomValues, 128) + 127)/255.0)).';
end

function [labels, boxes] = placeLabels(labels, font, W, H)
% placeLabels  Move the labels inside the image and find their boxes.
%   [labels, boxes] = placeLabels(labels, font, W, H) moves each
%   label's x,y so its text is inside the W x H image, and returns its
%   clearing box, one row [left top right bottom] per label, in cairo
%   coordinates.
%
%   Port of add_text's placement (valign 'C', halign 'L'), plus the
%   constellation labels' own clamp, which uses the SHORT name's
%   extents before add_text runs.
boxes = zeros(numel(labels), 4);                % [left top right bottom], cairo coordinates
if isempty(labels)
    return
end
texts = [labels.text];
clampNames = [labels.clampName];
toMeasure = unique([texts, clampNames(clampNames ~= "")]);
extents = measureTextExtents(toMeasure, font);
[~, extentRow] = ismember(texts, toMeasure);
margin = 2.0;
for k = 1:numel(labels)
    labelX = labels(k).x;
    labelY = labels(k).y;
    if labels(k).clampName ~= ""
        clampExtent = extents(toMeasure == labels(k).clampName, :);
        labelX = max(labelX, 0);
        if labelY < clampExtent(4)
            labelY = clampExtent(4);
        end
        if labelX + clampExtent(3) > W
            labelX = W - clampExtent(3);
        end
        if labelY + clampExtent(4) > H
            labelY = H - clampExtent(4);
        end
    end
    textExtent = extents(extentRow(k), :);
    boxLeft = labelX + textExtent(1);
    boxRight = boxLeft + textExtent(3) + textExtent(1);
    boxTop = labelY + textExtent(2);
    boxBottom = boxTop + textExtent(4);
    boxLeft = boxLeft - margin;
    boxTop = boxTop - margin;
    boxRight = boxRight + margin + 1;
    boxBottom = boxBottom + margin + 1;
    % Move text away from the image's edges; only the violated side of
    % the box moves with it.
    if boxLeft < 0
        labelX = labelX - boxLeft;
        boxLeft = 0;
    end
    if boxTop < 0
        labelY = labelY - boxTop;
        boxTop = 0;
    end
    if boxRight > W
        labelX = labelX - (boxRight - W);
        boxRight = W;
    end
    if boxBottom > H
        labelY = labelY - (boxBottom - H);
        boxBottom = H;
    end
    labels(k).x = labelX;
    labels(k).y = labelY;
    boxes(k, :) = [boxLeft boxTop boxRight boxBottom];
end
end

function layer = addTextOutline(layer, H, W)
% addTextOutline  Add add_text's black outline to a text layer.
%   layer = addTextOutline(layer, H, W) adds a 1-pixel black outline
%   around the text of layer (from plotHelpers.renderLayer) for an
%   H x W image.
%
%   add_text draws every label nine times in black, shifted by one
%   pixel in each direction, before drawing it in color. Here each
%   label is drawn once and the outline is computed from its coverage
%   a: nine shifted copies drawn OVER each other cover
%   1 - prod(1 - a_shifted). The colored text then goes OVER the
%   outline (the outline adds alpha but no color). Where labels
%   overlap, all outlines end up under all text, where cairo
%   interleaves them label by label.
if isempty(layer.index)
    return
end
[textRow, textCol] = ind2sub([H W], layer.index);
boxRows = max(1, min(textRow) - 1):min(H, max(textRow) + 1);
boxCols = max(1, min(textCol) - 1):min(W, max(textCol) + 1);
boxH = numel(boxRows);
boxW = numel(boxCols);
localIndex = sub2ind([boxH boxW], textRow - boxRows(1) + 1, textCol - boxCols(1) + 1);
paddedAlpha = zeros(boxH + 2, boxW + 2, "single");  % one pixel of padding
paddedAlpha(sub2ind([boxH+2, boxW+2], textRow - boxRows(1) + 2, textCol - boxCols(1) + 2)) = layer.alpha;
uncovered = ones(boxH, boxW, "single");
for dy = -1:1
    for dx = -1:1
        uncovered = uncovered.*(1 - paddedAlpha((2:boxH+1)+dy, (2:boxW+1)+dx));
    end
end
outline = 1 - uncovered;
textAlpha = paddedAlpha(2:boxH+1, 2:boxW+1);
totalAlpha = textAlpha + outline.*(1 - textAlpha);
keep = find(totalAlpha > 0);
sourcePixel = zeros(boxH, boxW, "uint32");      % which text pixel, if any
sourcePixel(localIndex) = 1:numel(localIndex);
fromPixel = sourcePixel(keep);
pixelColor = zeros(numel(keep), 3, "single");   % outline-only pixels stay black
pixelColor(fromPixel > 0, :) = layer.color(fromPixel(fromPixel > 0), :);
[keepRow, keepCol] = ind2sub([boxH boxW], keep);
layer.index = sub2ind([H W], keepRow + boxRows(1) - 1, keepCol + boxCols(1) - 1);
layer.color = pixelColor;
layer.alpha = totalAlpha(keep);
end

function mask = labelMask(boxes, H, W)
% labelMask  The mask that clears the shapes behind the labels.
%   mask = labelMask(boxes, H, W) is an H x W single array: 1
%   everywhere, with each label box (from placeLabels) filled with
%   alpha 0 (OPERATOR_SOURCE), antialiased at fractional edges -- pixel
%   k (0-based) covers [k, k+1], and a box covering fraction f of a
%   pixel leaves (1 - f) of what was there.
mask = ones(H, W, "single");
for k = 1:size(boxes, 1)
    [cols, coverX] = coverage(boxes(k, 1), boxes(k, 3), W);
    [rows, coverY] = coverage(boxes(k, 2), boxes(k, 4), H);
    if isempty(cols) || isempty(rows)
        continue
    end
    mask(rows, cols) = mask(rows, cols).*(1 - coverY(:)*coverX(:).');
end
end

function [pixels, fraction] = coverage(low, high, n)
% coverage  The pixels an interval covers, and how much of each.
%   [pixels, fraction] = coverage(low, high, n) returns the 1-based
%   pixels (of n) overlapping [low, high], in cairo coordinates, and
%   the fraction of each that is covered.
first = max(0, floor(low));
last = min(n - 1, ceil(high) - 1);
k = (first:last).';
fraction = single(max(0, min(k + 1, high) - max(k, low)));
pixels = k + 1;
end

function extents = measureTextExtents(labels, font)
% measureTextExtents  The ink box of each label as MATLAB draws it.
%   extents = measureTextExtents(labels, font) returns, for the string
%   array labels drawn in font (struct with fields name, weight and
%   size in pixels), an N x 4 array with one row per label: [xBearing,
%   yBearing, width, height] in pixels. xBearing and yBearing are the
%   ink box's left and top edges relative to the text origin (the left
%   end of the baseline); yBearing is negative above the baseline.
%
%   These are the equivalent of cairo_text_extents' x_bearing,
%   y_bearing, width and height, which add_text uses to keep labels
%   inside the image and to clear the shapes behind them. MATLAB has no
%   such query, so every label is drawn once, each in its own cell of a
%   grid in a hidden figure, and its inked pixels are measured.

labels = string(labels(:));
n = numel(labels);
extents = zeros(n, 4);
if n == 0
    return
end
% Cells: 3 em tall, with the baseline 1 em above the bottom; 1 em of room
% left of the origin and after the longest label (at most 1 em per
% character). The grid is kept well under the largest figure MATLAB will
% render.
em = ceil(font.size);
cellHeight = 3*em;
cellWidth = em*(max(strlength(labels)) + 2);
maxSide = 4000;
nRows = min(n, max(1, floor(maxSide/cellHeight)));
nCols = ceil(n/nRows);
[fig, ax] = plotHelpers.canvas([nRows*cellHeight, nCols*cellWidth]);
closer = onCleanup(@() close(fig));
cellRow = mod((0:n-1).', nRows);
cellCol = floor((0:n-1).'/nRows);
top = cellRow*cellHeight;               % cairo coordinates of each cell
left = cellCol*cellWidth;
baseline = top + 2*em;
origin = left + em;
for k = 1:n
    drawLabel(ax, labels(k), origin(k), baseline(k), [1 1 1], font);
end
ink = max(plotHelpers.captureFrame(fig), [], 3) > 64;

for k = 1:n
    % Image pixel j (1-based) covers cairo coordinates [j-1, j].
    cellInk = ink(top(k)+(1:cellHeight), left(k)+(1:cellWidth));
    inkRows = find(any(cellInk, 2));
    inkCols = find(any(cellInk, 1));
    if isempty(inkRows)
        continue
    end
    inkTop = top(k) + inkRows(1) - 1;
    inkBottom = top(k) + inkRows(end);
    inkLeft = left(k) + inkCols(1) - 1;
    extents(k, :) = [inkLeft-origin(k), inkTop-baseline(k), ...
        inkCols(end)-inkCols(1)+1, inkBottom-inkTop];
end
end

function drawLabel(ax, label, x, y, color, font)
% drawLabel  Draw text as cairo_move_to + cairo_show_text do.
%   drawLabel(ax, label, x, y, color, font) draws label on axes ax with
%   the left end of its baseline at cairo coordinates (x, y), in font
%   (struct with fields name, weight and size in pixels).
%
%   MATLAB puts a "baseline"-aligned string's baseline one pixel lower
%   than cairo does (measured against cairo_text_extents for
%   plot-constellations' font; widths and heights agree), so the text
%   is placed one pixel higher to line up.

text(ax, x + 0.5, y - 0.5, label, Color=color, FontName=font.name, ...
    FontWeight=font.weight, FontUnits="pixels", FontSize=font.size, ...
    HorizontalAlignment="left", VerticalAlignment="baseline", ...
    Interpreter="none", Margin=eps);
end

function conIndex = constellationContaining(ra, dec, boundaries)
% constellationContaining  The constellation whose boundary contains a
%   position.
%   conIndex = constellationContaining(ra, dec, boundaries) returns the
%   0-based CON_* number (as the C code returns it) of the constellation
%   whose boundary contains the scalar RA,Dec (degrees), or -1 if none
%   does. boundaries is the catalogs struct's boundaries.
%
%   Port of constellation_containing
%   (catalogs/constellation-boundaries.c): each constellation's
%   boundary points are projected onto the tangent plane at RA,Dec
%   (star_coords); a constellation with any point on the far side of
%   the sky is skipped, otherwise the query point -- the origin of that
%   plane -- is tested against its boundary polygon (point_in_polygon,
%   util/mathutil.c). The first containing constellation, in CON_*
%   order, wins.

queryXyz = radecToXyz(ra, dec);
boundaryXyz = radecToXyz(boundaries.ra, boundaries.dec);
[xy, ok] = projectToTangentPlane(boundaryXyz, queryXyz, true);
conIndex = -1;
for c = 0:(boundaries.nConstellations - 1)
    members = boundaries.con == c;
    if ~all(ok(members))
        continue
    end
    if pointInPolygon(0, 0, xy(members, 1), xy(members, 2))
        conIndex = c;
        return
    end
end
end

function inside = pointInPolygon(x, y, polyX, polyY)
% pointInPolygon  Whether a point is inside a polygon.
%   inside = pointInPolygon(x, y, polyX, polyY) is true if (x, y) is
%   inside the polygon with vertices (polyX, polyY).
%
%   Port of point_in_polygon (util/mathutil.c): ray crossing count over
%   edges (j = i-1, wrapping), skipping horizontal edges.
prevX = circshift(polyX, 1);
prevY = circshift(polyY, 1);
crosses = (polyY ~= prevY) & ...
    (((polyY <= y) & (y < prevY)) | ((prevY <= y) & (y < polyY))) & ...
    (x < (polyX + (prevX - polyX).*(y - polyY)./(prevY - polyY)));
inside = mod(nnz(crosses), 2) == 1;
end

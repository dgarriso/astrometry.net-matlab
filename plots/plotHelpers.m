classdef plotHelpers
    % plotHelpers  Helpers shared by plotObjs, plotIndx and plotNgc.
    %
    %   plotHelpers holds the code the three plot functions share, as
    %   static methods (plotHelpers.loadImage(...), ...). It is not meant
    %   to be called directly.
    %
    %   How the plots are drawn: each plot's overlay (circles, lines,
    %   text) is drawn with MATLAB graphics on a hidden figure (canvas),
    %   turned into color and alpha arrays (renderLayer), and composited
    %   numerically over the exact background image (compositeLayer). The
    %   image itself is never drawn through the graphics system: MATLAB
    %   resamples very large images when it renders them, so the
    %   background would not stay pixel-exact.
    %
    %   Coordinates: the canvas axes are in image pixels with y down,
    %   pixel (x,y) (1-based column x, row y) centered on data point
    %   (x,y). The C plotting programs draw with cairo, whose pixel k
    %   (0-based) covers [k, k+1], so a cairo coordinate c is data
    %   coordinate c + 0.5.
    %
    %   Static methods:
    %     - loadImage       The background image solve-field plots on.
    %     - readWcs         A .wcs file as the port's sip_t struct.
    %     - readColumns     Named columns of a .axy, .rdls or .match file.
    %     - canvas          A hidden figure to draw one overlay layer on.
    %     - renderLayer     A canvas as sparse premultiplied color and
    %                       alpha.
    %     - captureFrame    A canvas's whole frame, tile by tile if
    %                       needed.
    %     - captureWhole    print of a figure, checked for size.
    %     - tileMargin      Overlap around each tile of a tiled canvas.
    %     - compositeLayer  Lay a layer over an image (cairo OVER, with
    %                       a mask).
    %     - circles         Stroke circles (cairo_arc + cairo_stroke).
    %     - markers         One plotxy run's circle markers.
    %     - pixelsToPoints  A line width in pixels as MATLAB points.
    %     - glibcRandom     glibc's rand()/random() sequence after
    %                       srand(seed).
    %
    %   Porting Notes
    %     Ports the following from astrometry.net 0.97:
    %       - the image conversion solve-field runs before plotting:
    %         image2pnm --ppm (util/image2pnm.py), with jpegtopnm and
    %         an-fitstopnm (util/an-fitstopnm.c)
    %       - sip_read_header_file (util/sip_qfits.c), for .wcs files
    %       - plotxy's markers and bounds check (plot/plotxy.c,
    %         plot/plotstuff.c)
    %       - glibc's rand() and random() (stdlib/random_r.c)
    %
    %     cairo's drawing and compositing are reproduced with MATLAB
    %     graphics and numeric compositing, so the plots are not
    %     pixel-identical to solve-field's.
    %
    %   See also createPlots, plotObjs, plotIndx, plotNgc.

    methods (Static)

        function rgb = loadImage(imageFileName)
        % loadImage  The background image solve-field draws its plots on.
        %   rgb = plotHelpers.loadImage(imageFileName) returns the image
        %   as an H x W x 3 uint8 array. Row r of the result is FITS/PNM
        %   row r, so pixel (x,y) of a solver output (1-based FITS
        %   convention) sits at column x, row y.
        %
        %   Port of the conversion solve-field runs for its plots,
        %   image2pnm --ppm (util/image2pnm.py), whose result goes to
        %   plotxy and plot-constellations:
        %     - JPEG, PNG, TIFF and camera raw: imageToPnm (jpegtopnm,
        %       pngtopnm, tifftopnm, dcraw -4). A gray PGM is then
        %       turned into a gray PPM (pgmtoppm). The plots read the
        %       PPM 8 bits deep (cairoutils_read_ppm,
        %       util/cairoutils.c): any other maxval is scaled with
        %       netpbm's PPM_DEPTH,
        %       (v*255 + floor(maxval/2))/maxval, truncated.
        %     - FITS: an-fitstopnm (util/an-fitstopnm.c) with its
        %       defaults: the first plane of the primary HDU, read as
        %       float, mapped linearly so the 25th percentile is black
        %       and the 95th percentile is white. The percentiles come
        %       from 10000 pixels sampled with an unseeded random(),
        %       reproduced by glibcRandom.
            [~, ~, extension] = fileparts(imageFileName);
            if any(strcmpi(extension, [".fits", ".fit", ".fts"]))
                grayImage = fitsToGray(imageFileName);
            else
                [grayImage, maxval] = imageToPnm(imageFileName);
                if maxval ~= 255
                    grayImage = uint8(floor((double(grayImage)*255 + floor(maxval/2))/maxval));
                end
            end
            if size(grayImage, 3) == 3
                rgb = grayImage;
            else
                rgb = repmat(grayImage(:, :, 1), 1, 1, 3);
            end
        end

        function sip = readWcs(wcsFileName)
        % readWcs  Read a TAN or TAN-SIP solution from a .wcs file.
        %   sip = plotHelpers.readWcs(wcsFileName) returns the port's own
        %   sip_t struct (see getSolutionSip), so sipRadecToPixel can be
        %   used on it directly: wcstan (crval 1x2, crpix 1x2, cd 2x2,
        %   sin, imagew, imageh), a_order, b_order, ap_order, bp_order,
        %   and a, b, ap, bp (the coefficient of x^i y^j at element
        %   (i+1,j+1)).
        %
        %   Port of sip_read_header_file (util/sip_qfits.c) for the files
        %   solveField (writeWcsFile) and solve-field write: the primary
        %   header only, CTYPE "RA---TAN" or "RA---SIN", optionally with
        %   "-SIP" and A, B, AP and BP polynomials. A TAN-only file gives
        %   all-zero, order-0 polynomials, as sip_wrap_tan (util/sip.c)
        %   does.
            header = readHeaderCards(wcsFileName);
            ctype1 = string(headerValue(header, "CTYPE1", ""));
            if ~startsWith(ctype1, ["RA---TAN", "RA---SIN"])
                error("plotHelpers:unsupportedProjection", ...
                    "Unsupported CTYPE1 ""%s"" in ""%s"".", ctype1, wcsFileName);
            end
            tanWcs.crval = [headerValue(header, "CRVAL1"), headerValue(header, "CRVAL2")];
            tanWcs.crpix = [headerValue(header, "CRPIX1"), headerValue(header, "CRPIX2")];
            tanWcs.cd = [headerValue(header, "CD1_1"), headerValue(header, "CD1_2");
                         headerValue(header, "CD2_1"), headerValue(header, "CD2_2")];
            tanWcs.sin = startsWith(ctype1, "RA---SIN");
            tanWcs.imagew = headerValue(header, "IMAGEW", 0);
            tanWcs.imageh = headerValue(header, "IMAGEH", 0);
            sip.wcstan = tanWcs;
            hasSip = endsWith(ctype1, "-SIP");
            for polyName = ["a", "b", "ap", "bp"]
                order = 0;
                if hasSip
                    order = headerValue(header, upper(polyName)+"_ORDER", 0);
                end
                coefficients = zeros(order + 1);
                for i = 0:order
                    for j = 0:(order - i)
                        coefficients(i+1, j+1) = headerValue(header, sprintf("%s_%d_%d", upper(polyName), i, j), 0);
                    end
                end
                sip.(polyName + "_order") = order;
                sip.(polyName) = coefficients;
            end
        end

        function columns = readColumns(fileName, columnNames)
        % readColumns  Read named columns of a .axy, .rdls or .match file.
        %   columns = plotHelpers.readColumns(fileName, columnNames)
        %   returns a struct with one field per name in columnNames, as
        %   double, one row per table row.
        %
        %   The columns are read from the first FITS extension (the first
        %   field of the file) and found by name, as the C readers
        %   (xylist, rdlist, matchfile) find them.
            import matlab.io.fits.*
            fptr = openFile(fileName);
            closer = onCleanup(@() closeFile(fptr));
            movAbsHDU(fptr, 2);
            columns = struct();
            for name = string(columnNames)
                columns.(name) = double(readCol(fptr, getColName(fptr, char(name))));
            end
        end

        function [fig, ax] = canvas(imageSize)
        % canvas  A hidden figure for drawing one overlay layer.
        %   [fig, ax] = plotHelpers.canvas(imageSize) returns a hidden
        %   figure and its axes for an image of size imageSize ([H W ...]),
        %   one figure pixel per image pixel, in the coordinates described
        %   above.
        %
        %   The WebGL renderer draws a figure of more than about 33
        %   million pixels as solid black, so a canvas over 2^24 pixels
        %   gets a figure the size of one of its equal tiles (plus an
        %   overlap margin on every side) instead, and captureFrame moves
        %   the axes limits over each tile in turn. The figure is never
        %   resized: figure resizes take effect asynchronously, and a
        %   capture right after one can come back drawn at the old size
        %   and scaled to the new one.
            H = imageSize(1);
            W = imageSize(2);
            maxPixels = 2^24;
            tileSide = 4096;
            margin = plotHelpers.tileMargin;
            [figureHeight, figureWidth] = deal(H, W);
            if H*W > maxPixels
                % Tiles overlap only where they meet: a side that fits in
                % one tile keeps the canvas's own size.
                interior = tileSide - 2*margin;
                if H > interior
                    figureHeight = ceil(H/ceil(H/interior)) + 2*margin;
                end
                if W > interior
                    figureWidth = ceil(W/ceil(W/interior)) + 2*margin;
                end
            end
            % print draws a figure of 253 pixels or less on a side 1 pixel
            % too large, stretched (see captureWhole), so a small canvas
            % gets a larger figure, drawn in the same coordinates and
            % cropped to the canvas after capture.
            minSide = 254;
            figureHeight = max(figureHeight, minSide);
            figureWidth = max(figureWidth, minSide);
            % No menu bar or toolbar: they are not part of the canvas.
            fig = figure(Visible="off", Units="pixels", Position=[1 1 figureWidth figureHeight], ...
                Color="k", MenuBar="none", ToolBar="none");
            setappdata(fig, "canvasSize", [H W]);
            ax = axes(fig, Units="pixels", Position=[1 1 figureWidth figureHeight], Color="none");
            axis(ax, "off");
            ax.XLim = [0.5, figureWidth+0.5];
            ax.YLim = [0.5, figureHeight+0.5];
            ax.YDir = "reverse";
            hold(ax, "on");
        end

        function layer = renderLayer(fig)
        % renderLayer  Render a canvas as an overlay layer.
        %   layer = plotHelpers.renderLayer(fig) returns the premultiplied
        %   color and alpha (coverage) of every pixel something was drawn
        %   on -- the contents of a cairo ARGB32 surface, stored sparsely
        %   -- as a struct:
        %     index  N x 1 linear indices (into an H x W image) of the
        %            pixels with any coverage.
        %     color  N x 3 single in [0, 1], premultiplied by alpha.
        %     alpha  N x 1 single in [0, 1].
        %   The figure is left open.
        %
        %   The figure is captured twice, on a black and on a white
        %   background. A pixel covered with alpha a by color c reads a*c
        %   on black and a*c + (1 - a) on white, so the difference gives
        %   a, and the black capture is the premultiplied color.
            fig.Color = [0 0 0];
            onBlack = plotHelpers.captureFrame(fig);
            fig.Color = [1 1 1];
            onWhite = plotHelpers.captureFrame(fig);
            fig.Color = [0 0 0];
            nPixels = size(onBlack, 1)*size(onBlack, 2);
            maxIntensity = 255; % uint8 full scale
            index = find(any(onBlack > 0, 3) | any(onWhite < maxIntensity, 3));
            channels = index + [0, nPixels, 2*nPixels];
            blackValue = single(onBlack(channels))/maxIntensity;
            whiteValue = single(onWhite(channels))/maxIntensity;
            pixelAlpha = min(1, max(0, 1 - mean(whiteValue - blackValue, 2)));
            layer.index = index;
            layer.color = min(blackValue, pixelAlpha);
            layer.alpha = pixelAlpha;
        end

        function cdata = captureFrame(fig)
        % captureFrame  Capture the whole canvas of a figure from canvas.
        %   cdata = plotHelpers.captureFrame(fig) returns the canvas as an
        %   H x W x 3 uint8 array: one print, or one per tile when the
        %   canvas is bigger than its figure (see canvas), cropped to the
        %   canvas where the figure is larger (the minimum side).
        %
        %   Only the axes limits change between tiles. Where two tiles
        %   meet, each is drawn with tileMargin pixels of overlap and only
        %   its own part kept, so no kept pixel lies on a viewport edge
        %   inside the canvas, where a stroke clipped by the edge is
        %   antialiased differently.
            canvasSize = getappdata(fig, "canvasSize");
            figureSize = fig.Position([4, 3]);
            if all(figureSize >= canvasSize)
                cdata = plotHelpers.captureWhole(fig);
                cdata = cdata(1:canvasSize(1), 1:canvasSize(2), :);
                return
            end
            margin = plotHelpers.tileMargin;
            interior = figureSize - 2*margin;
            interior(figureSize >= canvasSize) = canvasSize(figureSize >= canvasSize);
            % Each tile's view starts margin pixels before the tile, but
            % never past the canvas's edges, so the outer edges are clipped
            % exactly where a single capture would clip them.
            viewStart = @(first, k) max(0, min(max(0, first - margin), canvasSize(k) - figureSize(k)));
            ax = findobj(fig, "Type", "axes");
            [xLimits, yLimits] = deal(ax.XLim, ax.YLim);
            restorer = onCleanup(@() set(ax, XLim=xLimits, YLim=yLimits));
            cdata = zeros([canvasSize, 3], "uint8");
            for top = 0:interior(1):canvasSize(1)-1
                rows = 1:min(interior(1), canvasSize(1) - top);
                viewTop = viewStart(top, 1);
                for left = 0:interior(2):canvasSize(2)-1
                    cols = 1:min(interior(2), canvasSize(2) - left);
                    viewLeft = viewStart(left, 2);
                    ax.XLim = 0.5 + viewLeft + [0, figureSize(2)];
                    ax.YLim = 0.5 + viewTop + [0, figureSize(1)];
                    tile = plotHelpers.captureWhole(fig);
                    cdata(top+rows, left+cols, :) = tile(top-viewTop+rows, left-viewLeft+cols, :);
                end
            end
        end

        function margin = tileMargin()
        % tileMargin  Overlap around each tile of a tiled canvas.
        %   margin = plotHelpers.tileMargin() is the overlap in pixels.
            margin = 16;
        end

        function cdata = captureWhole(fig)
        % captureWhole  print of a whole figure, checked for size.
        %   cdata = plotHelpers.captureWhole(fig) returns the figure as an
        %   H x W x 3 uint8 array, exactly the figure's size, or throws
        %   plotHelpers:frameSize.
        %
        %   print -RGBImage at ScreenPixelsPerInch (96 on Windows, macOS
        %   and Linux in R2026b) draws the figure off screen in MATLAB's
        %   logical pixels, one output pixel per figure pixel, the same
        %   resolution pixelsToPoints converts line widths with. The
        %   result does not depend on the display: getframe returned
        %   physical pixels (scaled by the Windows display scaling and
        %   limited to the screen's size) and, under matlab -batch,
        %   sometimes a stale size. For some figure sides of 253 pixels
        %   or less print returns 1 pixel more, the image stretched
        %   rather than padded; canvas avoids those sizes.
            expectedSize = fig.Position([4, 3]);
            resolution = "-r" + get(groot, "ScreenPixelsPerInch");
            cdata = print(fig, "-RGBImage", resolution);
            if ~isequal(size(cdata, [1, 2]), expectedSize)
                error("plotHelpers:frameSize", ...
                    "print returned a %dx%d image for a %dx%d figure.", ...
                    size(cdata, 1), size(cdata, 2), expectedSize(1), expectedSize(2));
            end
        end

        function rgb = compositeLayer(rgb, layer, mask)
        % compositeLayer  Lay an overlay layer over an image.
        %   rgb = plotHelpers.compositeLayer(rgb, layer) lays layer (from
        %   renderLayer) over rgb (H x W x 3 uint8) with cairo's OVER
        %   operator.
        %
        %   rgb = plotHelpers.compositeLayer(rgb, layer, mask) does so
        %   through mask, an H x W array in [0, 1] or a column with one
        %   value per layer pixel, as cairo_set_source_surface +
        %   cairo_mask_surface does: the layer's color and alpha are both
        %   scaled by the mask's alpha first.
        %
        %   The result is rounded back to 8 bits, as cairo's image
        %   surfaces are.
            layerColor = layer.color;
            layerAlpha = layer.alpha;
            if nargin > 2
                if numel(mask) ~= numel(layer.index)
                    mask = mask(layer.index);
                end
                mask = single(mask(:));
                layerColor = layerColor.*mask;
                layerAlpha = layerAlpha.*mask;
            end
            nPixels = size(rgb, 1)*size(rgb, 2);
            channels = layer.index + [0, nPixels, 2*nPixels];
            maxIntensity = 255; % uint8 full scale
            below = single(rgb(channels))/maxIntensity;
            rgb(channels) = uint8(round(maxIntensity*(layerColor + below.*(1 - layerAlpha))));
        end

        function circles(ax, x, y, radius, rgba, lineWidthPixels)
        % circles  Stroke circles, as cairo_arc + cairo_stroke does.
        %   plotHelpers.circles(ax, x, y, radius, rgba, lineWidthPixels)
        %   draws circles centered at (x, y) (vectors, data coordinates)
        %   on axes ax, all in one line object. radius is in pixels, a
        %   scalar or one per circle; rgba is a 1x3 color, or 1x4 with
        %   alpha; lineWidthPixels is the stroke width in pixels.
            if isempty(x)
                return
            end
            x = x(:).';
            y = y(:).';
            radius = radius(:).'.*ones(size(x));
            % Enough segments that the polygon's corners stay well under a
            % tenth of a pixel from the true circle.
            nSegments = max(24, ceil(pi/acos(1 - 0.1/max(radius))));
            theta = linspace(0, 2*pi, nSegments + 1).';
            lineX = [x+radius.*cos(theta); nan(size(x))];
            lineY = [y+radius.*sin(theta); nan(size(y))];
            line(ax, lineX(:), lineY(:), Color=rgba, ...
                LineWidth=plotHelpers.pixelsToPoints(lineWidthPixels), LineJoin="miter");
        end

        function markers(ax, imageSize, x, y, radius, color)
        % markers  One plotxy run's circle markers.
        %   plotHelpers.markers(ax, imageSize, x, y, radius, color) draws
        %   circles of the given radius and color, 2 pixels wide, at the
        %   FITS positions (x, y) on axes ax, for an image of size
        %   imageSize.
        %
        %   Port of plotxy (plot/plotxy.c) for a star list plotted with
        %   "-x 1 -y 1" and "-w 2": plotxy subtracts the offset and adds
        %   cairo's half pixel, so FITS position (x,y) lands on data point
        %   (x,y). Markers centered more than radius outside the image are
        %   skipped (plotstuff_marker_in_bounds, plot/plotstuff.c).
            cairoX = x - 1;
            cairoY = y - 1;
            keep = cairoX >= -radius & cairoX <= imageSize(2) + radius & ...
                   cairoY >= -radius & cairoY <= imageSize(1) + radius;
            plotHelpers.circles(ax, x(keep), y(keep), radius, color, 2);
        end

        function points = pixelsToPoints(pixels)
        % pixelsToPoints  A line width in pixels as MATLAB points.
        %   points = plotHelpers.pixelsToPoints(pixels) converts a width in
        %   screen pixels to the points MATLAB's LineWidth uses (1 point =
        %   1/72 inch).
            points = pixels*72/get(groot, "ScreenPixelsPerInch");
        end

        function values = glibcRandom(seed, n)
        % glibcRandom  glibc's rand()/random() sequence after srand(seed).
        %   values = plotHelpers.glibcRandom(seed, n) returns the first n
        %   values of glibc's rand()/random() after srand(seed) or
        %   srandom(seed), as an n x 1 double in [0, 2^31 - 1]. A negative
        %   seed is converted to unsigned int, as C does.
        %
        %   plot-constellations' color_for_radec seeds with
        %   srand(constellation number) and takes three rand() values as a
        %   color; an-fitstopnm's sample_percentiles calls random()
        %   without seeding it, which is glibc's default seed 1.
        %
        %   Port of glibc's generator (stdlib/random_r.c): rand() and
        %   random() are the same TYPE_3 additive-feedback generator, a
        %   31-word state seeded by a Lehmer (16807) recurrence and stepped
        %   310 times before the first value.
            lehmerMultiplier = 16807;
            lehmerModulus = 2147483647;     % 2^31 - 1
            schrageQuotient = 127773;       % Schrage's method: modulus div multiplier
            schrageRemainder = 2836;        % and modulus mod multiplier
            stateWords = 31;
            longLag = 31;
            shortLag = 3;
            nDiscarded = 310;
            seed = mod(seed, 2^32);         % C's int -> unsigned int
            if seed == 0
                seed = 1;
            end
            % __srandom_r stores the seed in an int32_t, so values >= 2^31
            % wrap to negative, and the recurrence's "/" and "%" are C's
            % truncating ones.
            word = seed - (seed >= 2^31)*2^32;
            state = zeros(stateWords, 1);
            state(1) = word;
            for i = 2:stateWords
                quotient = fix(word/schrageQuotient);
                remainder = rem(word, schrageQuotient);
                word = lehmerMultiplier*remainder - schrageRemainder*quotient;
                if word < 0
                    word = word + lehmerModulus;
                end
                state(i) = word;
            end
            state = mod(state, 2^32);       % the rest is uint32 arithmetic
            % The same stream written as one sequence (0-based):
            % r[31..33] = r[0..2], then r[i] = r[i-31] + r[i-3] mod 2^32;
            % output k (after the 310 discarded ones) is r[k+344] shifted
            % right by one.
            stream = [state; state(1:shortLag); zeros(nDiscarded + n, 1)];
            firstSum = stateWords + shortLag + 1;
            for i = firstSum:numel(stream)
                stream(i) = mod(stream(i-longLag) + stream(i-shortLag), 2^32);
            end
            values = floor(stream(firstSum-1+nDiscarded+(1:n))/2);
        end

    end
end

function grayImage = fitsToGray(fileName)
% fitsToGray  A FITS image as an-fitstopnm's default 8-bit output.
%   grayImage = fitsToGray(fileName) returns the first plane of the
%   primary HDU as an H x W uint8 array.
%
%   Port of an-fitstopnm (util/an-fitstopnm.c) with its defaults.
import matlab.io.fits.*
fptr = openFile(fileName);
closer = onCleanup(@() closeFile(fptr));
movAbsHDU(fptr, 1);
fitsSize = getImgSize(fptr);
if numel(fitsSize) >= 3
    fitsImage = readImg(fptr, ones(1, numel(fitsSize)), [fitsSize(1:2), ones(1, numel(fitsSize) - 2)]);
else
    fitsImage = readImg(fptr);
end
fitsImage = single(fitsImage);          % anqfits_readpix(..., PTYPE_FLOAT)
[fitsHeight, fitsWidth] = size(fitsImage);

% sample_percentiles, margin 0: every pixel in raster order if there are
% fewer than NPIX, otherwise NPIX random (x, y) draws, x first.
maxSamples = 10000;
n = fitsWidth*fitsHeight;
if n < maxSamples
    samples = reshape(fitsImage.', [], 1);
else
    uniform = plotHelpers.glibcRandom(1, 2*maxSamples)/2^31;  % random() / (RAND_MAX + 1.0)
    x = floor(fitsWidth*uniform(1:2:end));
    y = floor(fitsHeight*uniform(2:2:end));
    samples = fitsImage(sub2ind([fitsHeight, fitsWidth], y + 1, x + 1));
end
samples = sort(samples);
nSamples = numel(samples);
blackLevel = samples(min(nSamples - 1, max(0, floor(0.25*nSamples)))+1);
whiteLevel = samples(min(nSamples - 1, max(0, floor(0.95*nSamples)))+1);

% Float arithmetic, then round() and clamp to [0, 255]; C's MIN/MAX
% macros pass NaN through, and a NaN cast to uint8 comes out 0 on x86-64.
maxIntensity = 255; % uint8 full scale
scale = single(maxIntensity)/(whiteLevel - blackLevel);
value = round(double((fitsImage - blackLevel)*scale));
value(isnan(value)) = 0;
grayImage = uint8(min(maxIntensity, max(0, value)));
end

function header = readHeaderCards(fileName)
% readHeaderCards  The value cards of a FITS primary header.
%   header = readHeaderCards(fileName) returns all "KEY = value" cards
%   of the primary header as a dictionary from keyword to its value
%   (double, or string for quoted values).
keyLength = 8; % keyword in columns 1-8, "= " in 9-10
valueColumn = 11;
import matlab.io.fits.*
fptr = openFile(fileName);
closer = onCleanup(@() closeFile(fptr));
nKeys = getHdrSpace(fptr);
header = dictionary(string.empty, {});
for k = 1:nKeys
    card = string(readRecord(fptr, k));
    if strlength(card) < valueColumn - 1 || extractBetween(card, keyLength + 1, keyLength + 2) ~= "= "
        continue
    end
    key = strtrim(extractBefore(card, keyLength + 1));
    valueText = strtrim(extractAfter(card, valueColumn - 1));
    if startsWith(valueText, "'")
        quoted = extractBetween(valueText, "'", "'");
        value = strtrim(quoted(1));
    else
        valueText = strtrim(extractBefore(valueText + "/", "/"));
        value = str2double(valueText);
    end
    header(key) = {value};
end
end

function value = headerValue(header, key, defaultValue)
% headerValue  The value of a FITS header keyword.
%   value = headerValue(header, key) returns the value of key in header
%   (from readHeaderCards), or throws plotHelpers:missingKeyword.
%
%   value = headerValue(header, key, defaultValue) returns defaultValue
%   if key is missing.
if isKey(header, key)
    value = header{key};
elseif nargin > 2
    value = defaultValue;
else
    error("plotHelpers:missingKeyword", "Missing header keyword %s.", key);
end
end

function [pixels, maxval] = imageToPnm(fileName)
% imageToPnm  Decode a JPEG, PNG, TIFF or raw image as solve-field does.
%
%   [pixels, maxval] = imageToPnm(fileName) returns the pixels of the
%   PNM image that astrometry.net's image2pnm makes from the image:
%   H x W for a gray image, H x W x 3 for a color one, with the PNM's
%   maxval. extractStars converts the result to grayscale (ppmtopgm,
%   pbmtopgm) for star extraction; plotHelpers.loadImage scales it to
%   8 bits for the plots.
%
%   Input Arguments
%     fileName - Image file name
%       string scalar | character vector
%       A JPEG (.jpg, .jpeg), PNG (.png), TIFF (.tif, .tiff) or camera
%       raw image (.cr2, .cr3, .nef, .nrw, .arw, .raf, .orf, .rw2, .pef,
%       .dng).
%
%   Output Arguments
%     pixels - The PNM image
%       logical matrix (a 1-bit image, true = white, maxval 1) | uint8
%       array (maxval up to 255) | uint16 array (maxval 65535)
%     maxval - The PNM maxval
%       1 | 3 | 15 | 255 | 65535
%
%   Errors
%     imageToPnm:unsupportedTiff  The TIFF is of a kind not supported:
%         floating-point or signed samples, a sample size other than 1,
%         8 or 16 bits, gray with alpha, CMYK or another color space.
%         tifftopnm cannot read most of these; the others are rare.
%     imageToPnm:unsupportedRaw  The raw file is not from a Bayer sensor
%         (see readCameraRaw).
%
%   Porting Notes
%     Ports the conversion of util/image2pnm.py (astrometry.net 0.97)
%     and the netpbm 11.10 programs it runs, as solve-field uses them:
%       - JPEG: jpegtopnm.
%       - PNG: pngtopnm. A palette image becomes its colors; 2- and
%         4-bit gray keeps its values (imread scales them to 0-255);
%         alpha and gamma are ignored.
%       - TIFF: tifftopnm, the first page only. tifftopnm reads through
%         libtiff's 8-bit RGBA interface (TIFFReadRGBAImage), so:
%           - 16-bit samples keep only 8 bits: gray v becomes
%             floor(v/256)*257, color round(v/257)*257 (maxval stays
%             65535)
%           - unassociated alpha is multiplied into the color, at 8 bits
%           - a 16-bit colormap is scaled to 8 bits by floor(v*255/65535)
%           - the Orientation tag is applied
%       - Camera raw: "dcraw -4" (readCameraRaw), a 16-bit linear sRGB
%         image.
%
%     Differences from solve-field, both cases it cannot read:
%       - TIFF Orientation 5 to 8 (rotated by 90 degrees) is rotated
%         correctly; tifftopnm returns a square crop of the image,
%         mirrored, padded with zeros.
%       - The TIFFs rejected with imageToPnm:unsupportedTiff: tifftopnm
%         returns garbage for 32-bit samples and fails for gray with
%         alpha; CMYK and the rest are not supported here.
%
%   See also imread, readCameraRaw, extractStars, plotHelpers.

[~, ~, extension] = fileparts(fileName);
if any(strcmpi(extension, [".tif", ".tiff"]))
    [pixels, maxval] = readTiff(fileName);
    return
end
if any(strcmpi(extension, [".cr2", ".cr3", ".nef", ".nrw", ".arw", ".raf", ".orf", ".rw2", ".pef", ".dng"]))
    pixels = readCameraRaw(fileName);
    maxval = 65535;
    return
end

% Ask for the alpha channel so that imread does not composite it.
[pixels, map, ~] = imread(fileName);
maxval = 255;
if ~isempty(map)
    pixels = paletteColors(pixels, round(map*255));
elseif islogical(pixels)
    maxval = 1;
elseif isa(pixels, "uint16")
    maxval = 65535;
elseif strcmpi(extension, ".png")
    info = imfinfo(fileName);
    if info.BitDepth < 8
        % imread scales 2- and 4-bit gray to 0-255; pngtopnm keeps the
        % values, with maxval 2^depth - 1.
        maxval = 2^info.BitDepth - 1;
        pixels = pixels/(255/maxval);
    end
end
end

function [pixels, maxval] = readTiff(fileName)
% readTiff  The first page of a TIFF as tifftopnm reads it.
info = imfinfo(fileName);
info = info(1);
bits = unique(info.BitsPerSample);
nSamples = info.SamplesPerPixel;
photometric = string(info.PhotometricInterpretation);
reason = "";
if isfield(info, "SampleFormat") && info.SampleFormat ~= "Unsigned integer"
    reason = info.SampleFormat + " samples";
elseif ~isscalar(bits) || ~any(bits == [1 8 16])
    reason = sprintf("%s-bit samples", strjoin(string(info.BitsPerSample), "/"));
elseif any(photometric == ["BlackIsZero", "WhiteIsZero"]) && nSamples ~= 1
    reason = "gray with alpha";
elseif photometric == "WhiteIsZero" && bits == 16
    reason = "16-bit WhiteIsZero";
elseif photometric == "RGB" && ~any(nSamples == [3 4])
    reason = sprintf("RGB with %d samples per pixel", nSamples);
elseif ~any(photometric == ["BlackIsZero", "WhiteIsZero", "RGB", "RGB Palette"])
    reason = photometric + " color";
end
if reason ~= ""
    error("imageToPnm:unsupportedTiff", ...
        "Unsupported TIFF image ""%s"" (%s). Supported: 1-, 8- and " + ...
        "16-bit unsigned gray, RGB, RGB with alpha, and palette images.", ...
        fileName, reason);
end

[pixels, map] = imread(fileName, 1);
maxval = 255;
if ~isempty(map)
    % libtiff takes a colormap with no entry above 255 as 8-bit, and
    % scales a 16-bit one with floor(v*255/65535).
    map16 = round(map*65535);
    if any(map16(:) > 255)
        map16 = floor(map16*255/65535);
    end
    pixels = paletteColors(pixels, map16);
elseif islogical(pixels)
    maxval = 1;
end

alpha = [];
if nSamples == 4
    alpha = double(pixels(:, :, 4));
    pixels = pixels(:, :, 1:3);
    % libtiff multiplies only unassociated alpha (ExtraSamples 2) into
    % the color; associated and unspecified alpha are left alone.
    if ~(isfield(info, "ExtraSamples") && info.ExtraSamples(1) == 2)
        alpha = [];
    end
end
if isa(pixels, "uint16")
    maxval = 65535;
    samples = double(pixels);
    if size(pixels, 3) == 3
        samples = round(samples/257);
    else
        samples = floor(samples/256);
    end
    if ~isempty(alpha)
        samples = round(samples.*round(alpha/257)/255);
    end
    pixels = uint16(samples*257);
elseif ~isempty(alpha)
    pixels = uint8(round(double(pixels).*alpha/255));
end

orientation = 1;
if isfield(info, "Orientation")
    orientation = info.Orientation;
end
pixels = applyOrientation(pixels, orientation);
end

function rgb = paletteColors(indices, map)
% paletteColors  The H x W x 3 uint8 colors of a palette image, given
%   0-based indices and a colormap of 8-bit values.
rgb = uint8(reshape(map(double(indices) + 1, :), [size(indices), 3]));
end

function pixels = applyOrientation(pixels, orientation)
% applyOrientation  Turn a TIFF's stored rows into the displayed image.
%   The TIFF Orientation tag says where row 0 and column 0 of the stored
%   image belong: 1 top-left (as stored), 2 top-right, 3 bottom-right,
%   4 bottom-left, 5 left-top, 6 right-top, 7 right-bottom, 8
%   left-bottom.
switch orientation
    case 2
        pixels = flip(pixels, 2);
    case 3
        pixels = rot90(pixels, 2);
    case 4
        pixels = flip(pixels, 1);
    case 5
        pixels = permute(pixels, [2 1 3]);
    case 6
        pixels = rot90(pixels, -1);
    case 7
        pixels = rot90(permute(pixels, [2 1 3]), 2);
    case 8
        pixels = rot90(pixels, 1);
end
end

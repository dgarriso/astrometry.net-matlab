function rgb = readCameraRaw(fileName)
% readCameraRaw  Decode a camera raw image as "dcraw -4" does.
%
%   rgb = readCameraRaw(fileName) returns the H x W x 3 uint16 sRGB image
%   that dcraw 9.28 writes for "dcraw -4" (16-bit, linear, no automatic
%   brightening), the conversion solve-field's image2pnm runs on a raw
%   file. imageToPnm calls it for the raw file extensions.
%
%   Input Arguments
%     fileName - Raw image file name
%       string scalar | character vector
%       A raw file from a camera with a Bayer sensor that rawread can
%       read.
%
%   Output Arguments
%     rgb - The image
%       H x W x 3 uint16 array (maxval 65535), turned upright as the
%       file's orientation says
%
%   Errors
%     imageToPnm:unsupportedRaw  The sensor is not a Bayer sensor with
%         one red, two green and one blue pixel in each 2x2 cell
%         (Fujifilm X-Trans, Sigma Foveon, monochrome and four-color
%         sensors), or its pixels are not square.
%
%   Porting Notes
%     Ports the steps of dcraw 9.28 (dcraw.c revision 1.478, "free for
%     all uses" except the Foveon functions, which are not ported) that
%     "dcraw -4" runs on a Bayer image, with LibRaw (rawread, rawinfo)
%     reading the file:
%       - the raw pixels: rawread's visible area, except for Canon, where
%         dcraw crops the full sensor with its own table of margins
%         (dcrawCanonCrop; LibRaw's crop can differ, e.g. by one row on
%         the EOS 5D Mark II). Sony's ARW2 format is 12-bit in dcraw
%         (sony_arw2_load_raw) and 14-bit in LibRaw, the same values
%         shifted left by 2, so they are shifted back.
%       - the black levels: rawinfo's BlackLevel, one per position in
%         the 2x2 CFA cell, which LibRaw takes from the masked pixels as
%         dcraw's crop_masked_pixels takes its per-color cblack[] (checked
%         on a frame whose four levels differ); adobe_coeff's black level
%         where it has one
%       - the saturation level, as dcraw sets "maximum": adobe_coeff's
%         where it has one (dcrawAdobeCoeff), else the decoder's (4095 for
%         ARW2), else (1 << tiff_bps) - 1, with the bits per sample of the
%         TIFF directory dcraw takes as the raw image. For files that are
%         not TIFF-based (CR3, RAF, ...) rawinfo's WhiteLevel, which can
%         differ from dcraw's.
%       - cam_xyz_coeff, for a camera that has a color matrix in
%         adobe_coeff: pre_mul (the daylight white balance dcraw uses
%         by default) and rgb_cam from the camera matrix, which is
%         inv(rawinfo's CameraToXYZ) rounded to the table's 1/10000
%         steps (LibRaw and dcraw share adobe_coeff), including dcraw's
%         Gauss-Jordan pseudoinverse. A camera without one keeps its raw
%         colors, as dcraw does (raw_color): pre_mul all 1, rgb_cam the
%         identity, and no conversion to sRGB.
%     dcraw's other per-camera code (thousands of lines in identify() and
%     its decoders) is not ported: these rules reproduce it for the
%     cameras checked (Canon EOS 70D and 5D Mark II, Nikon D800, Pentax
%     645Z, Sony ILCE-7R); for other cameras the image can differ.
%       - scale_colors (highlight mode 0): subtract the black level,
%         multiply by pre_mul/min(pre_mul)*65535/(saturation - black)
%         in single precision, truncate and clip; zero pixels stay zero
%       - border_interpolate(5) and ahd_interpolate (adaptive
%         homogeneity-directed demosaicing, Hirakawa and Parks), with
%         cielab's cube-root table
%       - convert_to_rgb for sRGB output (none for raw colors), then the
%         16-bit linear output curve, which leaves the values unchanged
%       - the output flip: ImageRotation (counter-clockwise) 90, 180 and
%         270 are dcraw's flip 5, 3 and 6
%     Every float that dcraw holds in single precision is rounded to
%     single at the same point, and the sums are taken in its order, so
%     the image is identical to dcraw's (checked on the EOS 70D test
%     frames, including a rotated one, and on the WHWangImages cameras).
%
%     dcraw's ahd_interpolate works on overlapping 512 x 512 tiles. Each
%     output pixel depends only on raw pixels within 5 rows and columns,
%     so the tiles give the same result as one pass over the image; the
%     port works on strips of rows to limit memory.
%
%   See also imageToPnm, rawread, rawinfo, dcrawAdobeCoeff, dcrawCanonCrop.

info = rawinfo(fileName);
layout = char(info.CFALayout);
if info.CFASensorType ~= "Bayer" || numel(layout) ~= 4 || ...
        ~isequal(sort(layout), 'BGGR')
    error("imageToPnm:unsupportedRaw", ...
        "Unsupported raw image ""%s"" (%s sensor, layout %s). Only Bayer " + ...
        "sensors are supported, not Fujifilm X-Trans, Sigma Foveon, " + ...
        "monochrome or four-color sensors.", fileName, info.CFASensorType, layout);
end
if info.ImageSizeInfo.PixelAspectRatio ~= 1
    error("imageToPnm:unsupportedRaw", ...
        "Unsupported raw image ""%s"" (pixel aspect ratio %g); only square " + ...
        "pixels are supported.", fileName, info.ImageSizeInfo.PixelAspectRatio);
end

make = info.MiscInfo.CameraMake;
% BlackLevel is 1 x 4 (top left, top right, bottom left, bottom right) or,
% for some cameras (Fujifilm GFX100S), the 2 x 2 cell itself.
black = reshape(double(info.ColorInfo.BlackLevel).', 1, []);
tiff = rawTiffInfo(fileName);
decoderMaximum = 0;

% The image dcraw keeps: for Canon, its own table of margins; otherwise
% LibRaw's visible area. LibRaw's CFALayout and BlackLevel are for the
% 2x2 cell at its visible area's corner, so a crop that starts an odd
% number of rows or columns away moves them to other cell positions.
canonCrop = [];
if make == "Canon"
    sensor = info.ImageSizeInfo.CFAImageSize;
    canonCrop = dcrawCanonCrop(sensor(2), sensor(1));
end
if isempty(canonCrop)
    raw = rawread(fileName);
else
    raw = rawread(fileName, VisibleImageOnly=false);
    raw = raw(canonCrop.top + (1:canonCrop.height), canonCrop.left + (1:canonCrop.width));
    start = info.ImageSizeInfo.VisibleImageStartLocation;
    shift = mod([canonCrop.top canonCrop.left] + 1 - start, 2);
    moved = zeros(1, 4);
    for k = 1:4
        moved(k) = 1 + 2*mod(floor((k - 1)/2) + shift(1), 2) + mod(mod(k - 1, 2) + shift(2), 2);
    end
    layout = layout(moved);
    black = black(moved);
    if canonCrop.filters ~= 0
        layout = filtersLayout(canonCrop.filters);
    end
end

% Sony's ARW2 format: dcraw decodes it to 12 bits (sony_arw2_load_raw,
% maximum 4095), LibRaw to 14 bits, the same values shifted left by 2.
if make == "Sony" && ~isempty(tiff) && tiff.compression == 32767 && ...
        tiff.bytes == tiff.width*tiff.height
    raw = bitshift(raw, -2);
    black = black/4;
    tiff.bps = 12;
    decoderMaximum = 4095;
end
[H, W] = size(raw);

% Each pixel's color (1 red, 2 green, 3 blue) and its position in the
% 2x2 CFA cell (1 top left, 2 top right, 3 bottom left, 4 bottom
% right), the order of layout and black.
color = zeros(H, W);
cellPosition = zeros(H, W);
for k = 1:4
    rows = 1 + floor((k - 1)/2):2:H;
    cols = 1 + mod(k - 1, 2):2:W;
    color(rows, cols) = strfind("RGB", layout(k));
    cellPosition(rows, cols) = k;
end

% adobe_coeff: a camera with a color matrix gets dcraw's white balance and
% sRGB conversion; without one dcraw leaves the colors raw (raw_color):
% pre_mul all 1, rgb_cam the identity, and no conversion.
entry = dcrawAdobeCoeff(make, info.MiscInfo.CameraModel);
rawColor = ~entry.hasMatrix;
if rawColor
    preMul = single([1 1 1]);
    rgbCam = eye(3, "single");
else
    camXyz = round(inv(info.ColorInfo.CameraToXYZ)*10000)/10000; %#ok<MINV> the matrix itself is needed
    [preMul, rgbCam] = camXyzCoeff(camXyz);
end
if entry.black ~= 0
    black(:) = entry.black;
end

% dcraw's saturation: the table's, else the decoder's, else
% (1 << tiff_bps) - 1. Files that are not TIFF-based keep LibRaw's.
if entry.maximum ~= 0
    saturation = entry.maximum;
elseif decoderMaximum ~= 0
    saturation = decoderMaximum;
elseif ~isempty(tiff) && tiff.bps > 0
    saturation = 2^tiff.bps - 1;
else
    saturation = double(info.ColorInfo.WhiteLevel(1));
end

native = scaleColors(raw, color, cellPosition, black, saturation, preMul);
clear raw cellPosition
image = borderInterpolate(native, color, 5);
image = ahdInterpolate(image, native, color, rgbCam);
clear native
if rawColor
    rgb = uint16(image);
else
    rgb = convertToRgb(image, rgbCam);
end
rgb = rot90(rgb, info.ImageSizeInfo.ImageRotation/90);
end

function layout = filtersLayout(filters)
% filtersLayout  The 2x2 CFA cell of dcraw's filters byte (FC(row, col) =
%   filters >> (((row << 1 & 14) | (col & 1)) << 1) & 3, with 0 red, 1
%   and 3 green, 2 blue), in the order top left, top right, bottom left,
%   bottom right.
names = 'RGBG';
layout = blanks(4);
for k = 1:4
    row = floor((k - 1)/2);
    col = mod(k - 1, 2);
    layout(k) = names(1 + bitand(bitshift(filters, -2*(2*row + col)), 3));
end
end

function tiff = rawTiffInfo(fileName)
% rawTiffInfo  The raw image's TIFF directory as dcraw's apply_tiff picks
%   it: of all directories (the IFD chain and their SubIFDs) that are not
%   JPEG-compressed RGB, the one with the most width*height*bits. Returns
%   a struct with fields width, height, bps (BitsPerSample, 0 if absent),
%   compression and bytes (the sum of StripByteCounts), or [] if the file
%   is not TIFF-based (CR3, RAF, ...).
tiff = [];
fid = fopen(fileName, "r");
if fid < 0
    return
end
closeFile = onCleanup(@() fclose(fid));
order = string(fread(fid, [1 2], "*char"));
if order == "II"
    endian = "ieee-le";
elseif order == "MM"
    endian = "ieee-be";
else
    return
end
if fread(fid, 1, "uint16", 0, endian) ~= 42
    return
end
best = 0;
queue = fread(fid, 1, "uint32", 0, endian);
seen = [];
while ~isempty(queue)
    offset = queue(1);
    queue(1) = [];
    if offset == 0 || any(seen == offset) || numel(seen) > 64
        continue
    end
    seen(end + 1) = offset; %#ok<AGROW> a handful of directories
    d = readIfd(fid, offset, endian);
    queue = [queue; d.subIfds(:); d.next]; %#ok<AGROW>
    size1 = d.width*d.height*max(d.bps, 1);
    if ~(d.compression == 6 && d.samples == 3) && size1 > best
        best = size1;
        tiff = rmfield(d, ["subIfds" "next" "samples"]);
    end
end
end

function d = readIfd(fid, offset, endian)
% readIfd  The tags of one TIFF directory that rawTiffInfo needs.
d = struct("width", 0, "height", 0, "bps", 0, "compression", 0, "bytes", 0, ...
    "samples", 1, "subIfds", [], "next", 0);
fseek(fid, offset, "bof");
count = fread(fid, 1, "uint16", 0, endian);
typeBytes = [1 1 2 4 8 1 1 2 4 8 4 8 4];
for k = 1:count
    entryStart = offset + 2 + 12*(k - 1);
    fseek(fid, entryStart, "bof");
    tag = fread(fid, 1, "uint16", 0, endian);
    type = fread(fid, 1, "uint16", 0, endian);
    n = fread(fid, 1, "uint32", 0, endian);
    if ~ismember(tag, [256 257 258 259 277 279 330]) || type < 1 || type > 13
        continue
    end
    if n*typeBytes(type) > 4
        fseek(fid, fread(fid, 1, "uint32", 0, endian), "bof");
    end
    if type == 3
        values = fread(fid, n, "uint16", 0, endian);
    else
        values = fread(fid, n, "uint32", 0, endian);
    end
    switch tag
        case 256, d.width = values(1);
        case 257, d.height = values(1);
        case 258, d.bps = values(1);
        case 259, d.compression = values(1);
        case 277, d.samples = values(1);
        case 279, d.bytes = sum(values);
        case 330, d.subIfds = values;
    end
end
fseek(fid, offset + 2 + 12*count, "bof");
d.next = fread(fid, 1, "uint32", 0, endian);
if isempty(d.next)
    d.next = 0;
end
end

function [preMul, rgbCam] = camXyzCoeff(camXyz)
% camXyzCoeff  dcraw's cam_xyz_coeff for 3 colors: pre_mul (float) and
%   rgb_cam (float), with the sums taken in the C order.
xyzRgb = [0.412453 0.357580 0.180423; 0.212671 0.715160 0.072169; 0.019334 0.119193 0.950227];
camRgb = zeros(3);
for i = 1:3
    for j = 1:3
        for k = 1:3
            camRgb(i, j) = camRgb(i, j) + camXyz(i, k)*xyzRgb(k, j);
        end
    end
end
preMul = zeros(1, 3);
for i = 1:3
    num = 0;
    for j = 1:3
        num = num + camRgb(i, j);
    end
    camRgb(i, :) = camRgb(i, :)/num;
    preMul(i) = 1/num;
end
preMul = single(preMul);
rgbCam = single(pseudoinverse(camRgb)');
end

function out = pseudoinverse(in)
% pseudoinverse  dcraw's Gauss-Jordan pseudoinverse (size 3).
work = zeros(3, 6);
for i = 1:3
    work(i, i + 3) = 1;
    for j = 1:3
        for k = 1:3
            work(i, j) = work(i, j) + in(k, i)*in(k, j);
        end
    end
end
for i = 1:3
    num = work(i, i);
    work(i, :) = work(i, :)/num;
    for k = 1:3
        if k == i
            continue
        end
        num = work(k, i);
        work(k, :) = work(k, :) - work(i, :)*num;
    end
end
out = zeros(3);
for i = 1:3
    for j = 1:3
        for k = 1:3
            out(i, j) = out(i, j) + work(j, k + 3)*in(i, k);
        end
    end
end
end

function native = scaleColors(raw, color, cellPosition, black, saturation, preMul)
% scaleColors  dcraw's scale_colors with highlight mode 0: pre_mul is
%   divided by its smallest value, scale_mul = pre_mul*65535/(saturation -
%   black) is a float, and val = (int)((val - cblack[c]) * scale_mul),
%   clipped. dcraw's main() makes black the smallest of the per-color
%   black levels cblack[], so the scale uses that and each pixel
%   subtracts its own color's level. A zero pixel is left at zero.
%   Returns each pixel's own scaled color, single.
pre = single(double(preMul)/double(min(preMul)));
scaleMul = single(double(pre)*65535.0/(saturation - min(black)));
value = single(raw);
pixelBlack = single(black(cellPosition));
pixelScale = scaleMul(color);
native = min(max(fix((value - pixelBlack).*pixelScale), 0), 65535);
native(raw == 0) = 0;
end

function image = borderInterpolate(native, color, border)
% borderInterpolate  dcraw's border_interpolate: within border pixels of
%   the edge, each missing color is the integer mean of that color's
%   pixels in the 3x3 window (clipped to the image). Returns H x W x 3
%   with each pixel's own color in place. Only the frame is computed:
%   each side's block of border+1 rows or columns holds every window it
%   needs.
[H, W] = size(native);
image = zeros(H, W, 3, "single");
for c = 1:3
    plane = zeros(H, W, "single");
    plane(color == c) = native(color == c);
    image(:, :, c) = plane;
end
blocks = {1:border + 1, 1:W, 1:border, []
          H - border:H, 1:W, 2:border + 1, []
          1:H, 1:border + 1, [], 1:border
          1:H, W - border:W, [], 2:border + 1};
for b = 1:4
    [rows, cols, keepRows, keepCols] = blocks{b, :};
    blockNative = double(native(rows, cols));
    blockColor = color(rows, cols);
    keep = false(numel(rows), numel(cols));
    if isempty(keepCols)
        keep(keepRows, :) = true;
    else
        keep(:, keepCols) = true;
    end
    for c = 1:3
        isC = blockColor == c;
        total = conv2(blockNative.*isC, ones(3), "same");
        count = conv2(double(isC), ones(3), "same");
        sel = keep & ~isC & count > 0;
        plane = image(rows, cols, c);
        plane(sel) = floor(total(sel)./count(sel));
        image(rows, cols, c) = plane;
    end
end
end

function image = ahdInterpolate(image, native, color, rgbCam)
% ahdInterpolate  dcraw's ahd_interpolate, on strips of output rows with
%   a 5-row halo. Output rows and columns 5 to H-6 and W-6 (0-based) are
%   written; the border keeps border_interpolate's values.
[H, W] = size(native);
% Strips of about 1.5 Mpx were fastest on 21-102 Mpx images (fixed row
% counts favored either the narrow or the wide images).
stripRows = max(64, 2*round(0.75e6/W));
halo = 5;
[xyzCam, cbrtTable] = cielabInit(rgbCam);
columns = 0:W - 1;
for first = 1 + halo:stripRows:H - halo
    last = min(first + stripRows - 1, H - halo);
    strip = first - halo:last + halo;
    out = ahdStrip(native(strip, :), color(strip, :), (strip - 1)', columns, ...
        H, W, xyzCam, cbrtTable);
    image(first:last, 1 + halo:W - halo, :) = out(1 + halo:end - halo, 1 + halo:W - halo, :);
end
end

function out = ahdStrip(N, C, row0, col0, H, W, xyzCam, cbrtTable)
% ahdStrip  AHD on one strip of rows (all columns). row0 and col0 are
%   the 0-based image coordinates the C loop bounds test. Values are
%   integers below 2^24 held in single, so the integer arithmetic is
%   exact; >> on a negative int is floor. Neighbors are slices of
%   zero-padded copies; outside the C loop bounds no value is read for
%   an output pixel.
[Hs, Ws] = size(N);
region = @(lo, hiExcl, loC, hiExclC) (row0 >= lo & row0 < hiExcl) & (col0 >= loC & col0 < hiExclC);
Np = pad(N);

% The four positions of the 2x2 CFA cell (phases) are handled apart, so
% each pixel computes only the formula dcraw applies to its color. A
% phase is the strip's rows pr:2:Hs and columns pc:2:Ws; atP is the
% neighbor at offset (dr, dc) of each of its pixels, read from a
% zero-padded copy.
atP = @(A, dr, dc, pr, pc) A(2 + pr + dr:2:Hs + 2 + dr, 2 + pc + dc:2:Ws + 2 + dc);
phaseRows = {1:2:Hs, 2:2:Hs};
phaseCols = {1:2:Ws, 2:2:Ws};
phaseColor = C(1:2, 1:2);

% Green at the red and blue pixels with 2 <= row < H-2, 2 <= col < W-2,
% interpolated along the row (d = 1) and along the column (d = 2) and
% limited to the range of its two neighbors (ULIM); elsewhere 0. A green
% pixel keeps its own value.
okGreenRows = row0 >= 2 & row0 < H - 2;
okGreenCols = col0 >= 2 & col0 < W - 2;
green = {zeros(Hs, Ws, "like", N), zeros(Hs, Ws, "like", N)};
for pr = 1:2
    for pc = 1:2
        rows = phaseRows{pr};
        cols = phaseCols{pc};
        if phaseColor(pr, pc) == 2
            green{1}(rows, cols) = N(rows, cols);
            green{2}(rows, cols) = N(rows, cols);
            continue
        end
        ok = okGreenRows(rows) & okGreenCols(cols);
        center = N(rows, cols);
        left = atP(Np, 0, -1, pr, pc);
        right = atP(Np, 0, 1, pr, pc);
        alongRow = ulim(floor(((left + center + right)*2 - atP(Np, 0, -2, pr, pc) ...
            - atP(Np, 0, 2, pr, pc))/4), left, right);
        green{1}(rows, cols) = ok.*alongRow;
        up = atP(Np, -1, 0, pr, pc);
        down = atP(Np, 1, 0, pr, pc);
        alongCol = ulim(floor(((up + center + down)*2 - atP(Np, -2, 0, pr, pc) ...
            - atP(Np, 2, 0, pr, pc))/4), up, down);
        green{2}(rows, cols) = ok.*alongCol;
    end
end
clear left right up down alongRow alongCol center

% Red and blue for 3 <= row < H-3, 3 <= col < W-3: a green pixel takes
% its row neighbors' color from them and its column neighbors' color
% from those; a red or blue pixel takes the other of the two from its
% diagonals. Each is the neighbors' mean color difference from green,
% added to this pixel's green. Elsewhere a pixel has only its own color.
% (A green pixel on the strip's last row has no color below it and gets
% neither: dcraw's tables do not apply there, and the halo is not
% output.)
okRedBlueRows = row0 >= 3 & row0 < H - 3;
okRedBlueCols = col0 >= 3 & col0 < W - 3;
hasBelow = (1:Hs)' < Hs;
rgb = cell(1, 2);
lab = cell(1, 2);
for d = 1:2
    g = green{d};
    Gp = pad(g);
    planes = {zeros(Hs, Ws, "like", N), g, zeros(Hs, Ws, "like", N)};
    for pr = 1:2
        for pc = 1:2
            rows = phaseRows{pr};
            cols = phaseCols{pc};
            ok = okRedBlueRows(rows) & okRedBlueCols(cols);
            own = phaseColor(pr, pc);
            if own == 2
                below = phaseColor(3 - pr, pc);
                ok = ok & hasBelow(rows);
                center = N(rows, cols);
                rowSum = atP(Np, 0, -1, pr, pc) + atP(Np, 0, 1, pr, pc);
                rowValue = clip16(center + floor((rowSum - atP(Gp, 0, -1, pr, pc) ...
                    - atP(Gp, 0, 1, pr, pc))/2));
                planes{4 - below}(rows, cols) = ok.*rowValue;
                colSum = atP(Np, -1, 0, pr, pc) + atP(Np, 1, 0, pr, pc);
                colValue = clip16(center + floor((colSum - atP(Gp, -1, 0, pr, pc) ...
                    - atP(Gp, 1, 0, pr, pc))/2));
                planes{below}(rows, cols) = ok.*colValue;
            else
                planes{own}(rows, cols) = N(rows, cols);
                diagSum = atP(Np, -1, -1, pr, pc) + atP(Np, -1, 1, pr, pc) ...
                    + atP(Np, 1, -1, pr, pc) + atP(Np, 1, 1, pr, pc);
                diagValue = clip16(g(rows, cols) + floor((diagSum - atP(Gp, -1, -1, pr, pc) ...
                    - atP(Gp, -1, 1, pr, pc) - atP(Gp, 1, -1, pr, pc) - atP(Gp, 1, 1, pr, pc) + 1)/4));
                planes{4 - own}(rows, cols) = ok.*diagValue;
            end
        end
    end
    rgb{d} = cat(3, planes{:});
    lab{d} = cielab(rgb{d}, xyzCam, cbrtTable);
end
clear green rowValue colValue diagValue planes Gp rowSum colSum diagSum center

% Homogeneity maps for 4 <= row < H-4, 4 <= col < W-4: the number of
% the 4 neighbors (dir[] = left, right, up, down) whose lightness and
% chroma differences are within the thresholds leps and abeps. The a/b
% squared differences exceed 2^24, so they are summed in double. A
% pixel's difference to its right (lower) neighbor is that neighbor's
% difference to its left (upper) one, so each pair is computed once; the
% strip's outermost pixels compare with 0, as with zero padding.
okHomo = region(4, H - 4, 4, W - 4);
lightDiff = cell(2, 4);
chromaDiff = cell(2, 4);
for d = 1:2
    L = lab{d}(:, :, 1);
    A = lab{d}(:, :, 2);
    B = lab{d}(:, :, 3);
    pairs = abs(L(:, 2:end) - L(:, 1:end - 1));
    lightDiff{d, 1} = [abs(L(:, 1)) pairs];
    lightDiff{d, 2} = [pairs abs(L(:, end))];
    pairs = abs(L(2:end, :) - L(1:end - 1, :));
    lightDiff{d, 3} = [abs(L(1, :)); pairs];
    lightDiff{d, 4} = [pairs; abs(L(end, :))];
    pairs = double(A(:, 2:end) - A(:, 1:end - 1)).^2 + double(B(:, 2:end) - B(:, 1:end - 1)).^2;
    chromaDiff{d, 1} = [double(A(:, 1)).^2 + double(B(:, 1)).^2 pairs];
    chromaDiff{d, 2} = [pairs double(A(:, end)).^2 + double(B(:, end)).^2];
    pairs = double(A(2:end, :) - A(1:end - 1, :)).^2 + double(B(2:end, :) - B(1:end - 1, :)).^2;
    chromaDiff{d, 3} = [double(A(1, :)).^2 + double(B(1, :)).^2; pairs];
    chromaDiff{d, 4} = [pairs; double(A(end, :)).^2 + double(B(end, :)).^2];
end
clear L A B pairs
lightEps = min(max(lightDiff{1, 1}, lightDiff{1, 2}), max(lightDiff{2, 3}, lightDiff{2, 4}));
chromaEps = min(max(chromaDiff{1, 1}, chromaDiff{1, 2}), max(chromaDiff{2, 3}, chromaDiff{2, 4}));
homo = cell(1, 2);
for d = 1:2
    count = zeros(size(N), "single");
    for i = 1:4
        count = count + (lightDiff{d, i} <= lightEps & chromaDiff{d, i} <= chromaEps);
    end
    homo{d} = count.*okHomo;
end
clear lightDiff chromaDiff lab

% Each pixel takes the direction whose 3x3 sum of homogeneity is
% larger, or the mean of the two on a tie.
sum1 = conv2(homo{1}, ones(3, "single"), "same");
sum2 = conv2(homo{2}, ones(3, "single"), "same");
pick1 = sum1 > sum2;
pick2 = sum2 > sum1;
tie = ~(pick1 | pick2);
out = pick1.*rgb{1} + pick2.*rgb{2} + tie.*floor((rgb{1} + rgb{2})/2);
end

function [xyzCam, cbrtTable] = cielabInit(rgbCam)
% cielabInit  cielab(0,0): the cube-root table (float) and xyz_cam
%   (float), as dcraw computes them.
r = double(single((0:65535)'/65535.0));
cbrtTable = single(r);
high = r > 0.008856;
cbrtTable(high) = single(r(high).^(1/3.0));
cbrtTable(~high) = single(7.787*r(~high) + 16/116.0);
xyzRgb = [0.412453 0.357580 0.180423; 0.212671 0.715160 0.072169; 0.019334 0.119193 0.950227];
d65White = double(single([0.950456 1 1.088754]));
xyzCam = zeros(3, 3, "single");
for i = 1:3
    for j = 1:3
        acc = single(0);
        for k = 1:3
            acc = single(double(acc) + xyzRgb(i, k)*double(rgbCam(k, j))/d65White(i));
        end
        xyzCam(i, j) = acc;
    end
end
end

function lab = cielab(rgb, xyzCam, cbrtTable)
% cielab  dcraw's cielab: float sums from 0.5, the cube-root table, and
%   L, a, b truncated to integers (C's short).
f = cell(1, 3);
for i = 1:3
    x = single(0.5);
    for c = 1:3
        x = x + xyzCam(i, c)*rgb(:, :, c);
    end
    f{i} = cbrtTable(min(max(fix(x), 0), 65535) + 1);
end
L = fix(single(64)*(single(116)*f{2} - single(16)));
a = fix(single(32000)*(f{1} - f{2}));
b = fix(single(12800)*(f{2} - f{3}));
lab = cat(3, L, a, b);
end

function rgb = convertToRgb(image, rgbCam)
% convertToRgb  dcraw's convert_to_rgb for sRGB output (out_cam is
%   rgb_cam): float sums over the camera colors, truncated and clipped.
rgb = zeros(size(image), "uint16");
for i = 1:3
    acc = zeros(size(image, 1), size(image, 2), "single");
    for c = 1:3
        acc = acc + rgbCam(i, c)*image(:, :, c);
    end
    rgb(:, :, i) = min(max(fix(acc), 0), 65535);
end
end

function v = ulim(x, y, z)
% ulim  dcraw's ULIM: x limited to the range between y and z.
v = max(min(x, max(y, z)), min(y, z));
end

function v = clip16(x)
% clip16  dcraw's CLIP: limited to 0-65535.
v = min(max(x, 0), 65535);
end

function P = pad(A)
% pad  A with 2 zero rows and columns on every side.
P = zeros(size(A, 1) + 4, size(A, 2) + 4, "like", A);
P(3:end - 2, 3:end - 2) = A;
end

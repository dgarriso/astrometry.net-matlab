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
%       - the raw pixels: rawread's visible area, which is the image
%         dcraw crops (identical to "dcraw -D" on the test files)
%       - the black levels: rawinfo's BlackLevel, one per position in
%         the 2x2 CFA cell, which LibRaw takes from the masked pixels as
%         dcraw's crop_masked_pixels takes its per-color cblack[] (checked
%         on a frame whose four levels differ)
%       - the saturation level: dcraw's adobe_coeff table where it has
%         one (dcrawSaturation), else rawinfo's WhiteLevel. dcraw finds
%         the level for the other cameras in its decoders, which are not
%         ported, so for those cameras the result can differ from dcraw's
%         by a constant factor.
%       - cam_xyz_coeff: pre_mul (the daylight white balance dcraw uses
%         by default) and rgb_cam from the camera matrix, which is
%         inv(rawinfo's CameraToXYZ) rounded to the table's 1/10000
%         steps (LibRaw and dcraw share adobe_coeff), including dcraw's
%         Gauss-Jordan pseudoinverse
%       - scale_colors (highlight mode 0): subtract the black level,
%         multiply by pre_mul/min(pre_mul)*65535/(saturation - black)
%         in single precision, truncate and clip; zero pixels stay zero
%       - border_interpolate(5) and ahd_interpolate (adaptive
%         homogeneity-directed demosaicing, Hirakawa and Parks), with
%         cielab's cube-root table
%       - convert_to_rgb for sRGB output, then the 16-bit linear output
%         curve, which leaves the values unchanged
%       - the output flip: ImageRotation (counter-clockwise) 90, 180 and
%         270 are dcraw's flip 5, 3 and 6
%     Every float that dcraw holds in single precision is rounded to
%     single at the same point, and the sums are taken in its order, so
%     the image is identical to dcraw's (checked on the EOS 70D test
%     frames, including a rotated one).
%
%     dcraw's ahd_interpolate works on overlapping 512 x 512 tiles. Each
%     output pixel depends only on raw pixels within 5 rows and columns,
%     so the tiles give the same result as one pass over the image; the
%     port works on strips of rows to limit memory.
%
%   See also imageToPnm, rawread, rawinfo, dcrawSaturation.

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

raw = rawread(fileName);
[H, W] = size(raw);

% Each pixel's color (1 red, 2 green, 3 blue) and its position in the
% 2x2 CFA cell (1 top left, 2 top right, 3 bottom left, 4 bottom
% right), the order of CFALayout and of rawinfo's BlackLevel.
color = zeros(H, W);
cellPosition = zeros(H, W);
for k = 1:4
    rows = 1 + floor((k - 1)/2):2:H;
    cols = 1 + mod(k - 1, 2):2:W;
    color(rows, cols) = strfind("RGB", layout(k));
    cellPosition(rows, cols) = k;
end

camXyz = round(inv(info.ColorInfo.CameraToXYZ)*10000)/10000; %#ok<MINV> the matrix itself is needed
[preMul, rgbCam] = camXyzCoeff(camXyz);
saturation = dcrawSaturation(info.MiscInfo.CameraMake, info.MiscInfo.CameraModel);
if saturation == 0
    saturation = double(info.ColorInfo.WhiteLevel(1));
end
black = double(info.ColorInfo.BlackLevel);

native = scaleColors(raw, color, cellPosition, black, saturation, preMul);
clear raw cellPosition
image = borderInterpolate(native, color, 5);
image = ahdInterpolate(image, native, color, rgbCam);
clear native
rgb = convertToRgb(image, rgbCam);
rgb = rot90(rgb, info.ImageSizeInfo.ImageRotation/90);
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
stripRows = 256;
halo = 5;
[H, W] = size(native);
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
isG = C == 2;
region = @(lo, hiExcl, loC, hiExclC) (row0 >= lo & row0 < hiExcl) & (col0 >= loC & col0 < hiExclC);
Np = pad(N);
at = @(A, dr, dc) A(3 + dr:end - 2 + dr, 3 + dc:end - 2 + dc);

% Green at the red and blue pixels with 2 <= row < H-2, 2 <= col < W-2,
% interpolated along the row (d = 1) and along the column (d = 2) and
% limited to the range of its two neighbors (ULIM).
okGreen = ~isG & region(2, H - 2, 2, W - 2);
left = at(Np, 0, -1);
right = at(Np, 0, 1);
alongRow = ulim(floor(((left + N + right)*2 - at(Np, 0, -2) - at(Np, 0, 2))/4), left, right);
up = at(Np, -1, 0);
down = at(Np, 1, 0);
alongCol = ulim(floor(((up + N + down)*2 - at(Np, -2, 0) - at(Np, 2, 0))/4), up, down);
green = {isG.*N + okGreen.*alongRow, isG.*N + okGreen.*alongCol};
clear left right up down alongRow alongCol

% Red and blue for 3 <= row < H-3, 3 <= col < W-3: a green pixel takes
% its row neighbors' color from them and its column neighbors' color
% from those; a red or blue pixel takes the other of the two from its
% diagonals. Each is the neighbors' mean color difference from green,
% added to this pixel's green.
okRedBlue = region(3, H - 3, 3, W - 3);
colorBelow = [C(2:end, :); zeros(1, size(C, 2))];
greenSel = isG & okRedBlue;
redBlueSel = ~isG & okRedBlue;
fromRow = {greenSel & colorBelow == 3, [], greenSel & colorBelow == 1};
fromCol = {greenSel & colorBelow == 1, [], greenSel & colorBelow == 3};
fromDiag = {redBlueSel & C == 3, [], redBlueSel & C == 1};
isColor = {C == 1, [], C == 3};
rowSum = at(Np, 0, -1) + at(Np, 0, 1);
colSum = at(Np, -1, 0) + at(Np, 1, 0);
diagSum = at(Np, -1, -1) + at(Np, -1, 1) + at(Np, 1, -1) + at(Np, 1, 1);
rgb = cell(1, 2);
lab = cell(1, 2);
for d = 1:2
    g = green{d};
    Gp = pad(g);
    rowValue = clip16(N + floor((rowSum - at(Gp, 0, -1) - at(Gp, 0, 1))/2));
    colValue = clip16(N + floor((colSum - at(Gp, -1, 0) - at(Gp, 1, 0))/2));
    diagValue = clip16(g + floor((diagSum - at(Gp, -1, -1) - at(Gp, -1, 1) ...
        - at(Gp, 1, -1) - at(Gp, 1, 1) + 1)/4));
    planes = {[], g, []};
    for c = [1 3]
        planes{c} = isColor{c}.*N + fromRow{c}.*rowValue + fromCol{c}.*colValue ...
            + fromDiag{c}.*diagValue;
    end
    rgb{d} = cat(3, planes{:});
    lab{d} = cielab(rgb{d}, xyzCam, cbrtTable);
end
clear green rowValue colValue diagValue planes Gp rowSum colSum diagSum

% Homogeneity maps for 4 <= row < H-4, 4 <= col < W-4: the number of
% the 4 neighbors (dir[] = left, right, up, down) whose lightness and
% chroma differences are within the thresholds leps and abeps. The a/b
% squared differences exceed 2^24, so they are summed in double.
okHomo = region(4, H - 4, 4, W - 4);
shifts = [0 -1; 0 1; -1 0; 1 0];
lightDiff = cell(2, 4);
chromaDiff = cell(2, 4);
for d = 1:2
    Lp = pad(lab{d}(:, :, 1));
    Ap = pad(lab{d}(:, :, 2));
    Bp = pad(lab{d}(:, :, 3));
    for i = 1:4
        lightDiff{d, i} = abs(lab{d}(:, :, 1) - at(Lp, shifts(i, 1), shifts(i, 2)));
        chromaDiff{d, i} = double(lab{d}(:, :, 2) - at(Ap, shifts(i, 1), shifts(i, 2))).^2 ...
            + double(lab{d}(:, :, 3) - at(Bp, shifts(i, 1), shifts(i, 2))).^2;
    end
end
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

function smoothedImage = estimateSkyBackground(inputImage, ny, nx, halfBox)
% estimateSkyBackground  Estimate the sky background of an image.
%
%   smoothedImage = estimateSkyBackground(inputImage, ny, nx, halfBox)
%   is a smooth estimate of the sky under the stars:
%     1. Lay a grid over the image, with points halfBox pixels apart and
%        one more beyond each edge.
%     2. Take the median of the (2*halfBox+1)-square box around each grid
%        point. Medians ignore the stars.
%     3. Interpolate between the grid points with a quadratic kernel
%        that reaches 1.5 grid spacings, so each pixel gets at most 3 by
%        3 grid points' contributions.
%
%   Input Arguments
%     inputImage - The image
%       numeric matrix, rounded to single first
%     ny, nx - Image size
%       positive integer scalars: rows and columns
%     halfBox - Grid spacing and half-size of the median boxes
%       positive integer scalar, in pixels (extractStars' HalfBox)
%
%   Output Arguments
%     smoothedImage - The background
%       ny-by-nx double matrix holding exact single values
%
%   Algorithm
%     Section 2.2 of PlateSolvingAlgorithm.md, background estimation.
%
%   Porting Notes
%     Port of dmedsmooth, dmedsmooth_gridpoints, dmedsmooth_grid and
%     dmedsmooth_interpolate (util/dmedsmooth.c). Non-finite pixels
%     (possible in a FITS image) are left out of the medians, and a box
%     with at most one finite pixel gets 0, as in the C code.
%
%     The interpolation follows the C code's float32 arithmetic exactly,
%     which matches the reference build (-ffp-contract=off) bit for bit.
%     The C code adds the contributions grid point by grid point (grid
%     row j outer, column i inner); for a pixel p and grid point g on
%     each axis:
%       d = float(p - g) / float(size)                   (float32 divide)
%       kernel = float(0.5*(d - 1.5)*(d - 1.5))   if 0.5 <= d < 1.5
%                                                 (double)
%              = float(0.75 - (d*d))              if d < 0.5 (float
%                                                 product, double
%                                                 subtraction)
%              (grid point skipped otherwise)
%       smooth = smooth + xkernel*ykernel*grid           (float32)
%     Here the interpolation makes up to 9 whole-image passes, one per
%     (row slot, column slot) pair of contributing grid points, in the
%     same j-then-i order. A double-precision matrix product differed by
%     about 1 float32 ulp on 46% of pixels.
%
%   See also kthSmallest, extractStars.

inputImage = double(single(inputImage));

% 1. The grid points on each axis (dmedsmooth_gridpoints): halfBox apart,
%    centered, and one more beyond each end.

% The x grid points
nGridX = max(1, fix(nx/halfBox)) + 2;
offsetX = fix((nx - 1 - (nGridX - 3)*halfBox)/2);
gridX = zeros(1, nGridX);
for i = 2:nGridX-1
    gridX(i) = (i - 2)*halfBox + offsetX + 1;
end
gridX(1) = gridX(2) - halfBox;
gridX(nGridX) = gridX(nGridX-1) + halfBox;

% The x range of each grid point's median box, clipped to the image
gridLowX = zeros(1, nGridX);
gridHighX = zeros(1, nGridX);
for i = 1:nGridX
    gridLowX(i) = max(gridX(i) - halfBox, 1);
    gridHighX(i) = min(gridX(i) + halfBox, nx);
end

% The y grid points
nGridY = max(1, fix(ny/halfBox)) + 2;
offsetY = fix((ny - 1 - (nGridY - 3)*halfBox)/2);
gridY = zeros(1, nGridY);
for i = 2:nGridY-1
    gridY(i) = (i - 2)*halfBox + offsetY + 1;
end
gridY(1) = gridY(2) - halfBox;
gridY(nGridY) = gridY(nGridY-1) + halfBox;

% The y range of each grid point's median box, clipped to the image
gridLowY = zeros(1, nGridY);
gridHighY = zeros(1, nGridY);
for i = 1:nGridY
    gridLowY(i) = max(gridY(i) - halfBox, 1);
    gridHighY(i) = min(gridY(i) + halfBox, ny);
end

% 2. The median of each grid point's box (dmedsmooth_grid)
gridMedians = zeros(nGridY, nGridX);
for j = 1:nGridY
    for i = 1:nGridX
        % The median as dselip selects it, element nb/2 (0-based) of the
        % sorted finite pixels. Non-finite pixels (possible in a FITS
        % image) are skipped, and a box with at most one finite pixel
        % gets 0, as dmedsmooth_grid does ("nb > 1", else 0.0).
        samples = inputImage(gridLowY(j):gridHighY(j), gridLowX(i):gridHighX(i));
        samples = samples(isfinite(samples));
        nSamples = numel(samples);
        if nSamples > 1
            gridMedians(j, i) = kthSmallest(samples, fix(nSamples/2) + 1);
        else
            gridMedians(j, i) = 0.0;
        end
    end
end

% 3. Interpolate between the grid medians (dmedsmooth_interpolate): for
%    each pair of row and column slots, add the contributions of every
%    pixel that has a grid point in both (see the help).
gridMedians = single(gridMedians);
[ySlot, yKernel] = kernelSlots(ny, gridY, halfBox);
[xSlot, xKernel] = kernelSlots(nx, gridX, halfBox);

smoothed = zeros(ny, nx, "single");
for rowSlot = 1:3
    rows = find(ySlot(:, rowSlot) > 0);
    if isempty(rows)
        continue;
    end
    for colSlot = 1:3
        cols = find(xSlot(:, colSlot) > 0);
        if isempty(cols)
            continue;
        end
        % C: smooth += xkernel * ykernel * grid, all float32
        weight = xKernel(cols, colSlot)'.*yKernel(rows, rowSlot);
        gridValues = gridMedians(ySlot(rows, rowSlot), xSlot(cols, colSlot));
        smoothed(rows, cols) = smoothed(rows, cols) + weight.*gridValues;
    end
end
smoothedImage = double(smoothed);
end

function [slot, kernel] = kernelSlots(n, gridPos, halfBox)
% kernelSlots  The grid points that contribute to each pixel, on one axis.
%   [slot, kernel] = kernelSlots(n, gridPos, halfBox) gives, for each
%   pixel 1 to n, the up to 3 grid points that contribute to it, in grid
%   order (slot, n-by-3), and their float32 kernel values (kernel).
%   slot(p, s) is 0 where pixel p has fewer than s grid points. The
%   first and last grid spacings can be shorter than halfBox, so each
%   grid point has its own spacing on each side.
nGrid = numel(gridPos);
plusSize = halfBox*ones(1, nGrid);
minusSize = halfBox*ones(1, nGrid);
plusSize(1) = gridPos(2) - gridPos(1);
minusSize(2) = gridPos(2) - gridPos(1);
plusSize(nGrid-1) = gridPos(nGrid) - gridPos(nGrid-1);
minusSize(nGrid) = gridPos(nGrid) - gridPos(nGrid-1);

slot = zeros(n, 3);
kernel = zeros(n, 3, "single");
slotCount = zeros(n, 1);
positions = (1:n)';
for g = 1:nGrid
    % The C code's pixel window: (int)(grid -/+ 1.5*halfbox), 0-based,
    % clipped.
    grid0 = gridPos(g) - 1;
    windowFirst = max(0, fix(grid0 - halfBox*1.5)) + 1;
    windowLast = min(n - 1, fix(grid0 + halfBox*1.5)) + 1;
    inWindow = positions >= windowFirst & positions <= windowLast;
    delta = single(positions - gridPos(g));
    distance = zeros(n, 1, "single");
    isAfter = delta >= 0;
    distance(isAfter) = delta(isAfter)/single(plusSize(g));
    distance(~isAfter) = delta(~isAfter)/single(-minusSize(g));
    weight = zeros(n, 1, "single");
    outer = distance >= 0.5 & distance < 1.5;
    shifted = double(distance(outer)) - 1.5;
    weight(outer) = single((0.5*shifted).*shifted);
    inner = distance < 0.5;
    % C: 0.75 - (dy * dy): a float product, subtracted in double
    weight(inner) = single(0.75 - double(distance(inner).*distance(inner)));
    contributes = inWindow & (outer | inner);
    slotCount(contributes) = slotCount(contributes) + 1;
    slotIndex = sub2ind([n, 3], find(contributes), slotCount(contributes));
    slot(slotIndex) = g;
    kernel(slotIndex) = weight(contributes);
end
assert(all(slotCount <= 3), "dmedsmooth:tooManyContributions", ...
    "dmedsmooth: a pixel has more than 3 grid contributions.");
end

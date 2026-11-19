function noiseSigma = estimateNoiseSigma(inputImage, spacing, gridSize)
% estimateNoiseSigma  Estimate the noise level of an image.
%
%   noiseSigma = estimateNoiseSigma(inputImage, spacing, gridSize)
%   samples the differences between pixels spacing apart along the
%   diagonal, on a grid of gridSize-pixel steps (20 if gridSize is 0,
%   and at most a quarter of the image). The difference of two pixels
%   has sqrt(2) times the noise of one. With more than 10 samples, the
%   estimate is the value below which a fraction erf(n/sqrt(2)) of the
%   absolute differences lie, divided by n*sqrt(2), for n = 0.7 (raised
%   by 0.1 while the result is 0), which ignores stars; with 10 or
%   fewer, it is the root mean square of the differences.
%
%   Input Arguments
%     inputImage - The image
%       numeric matrix, rounded to single
%     spacing - Distance between the two pixels of a sample
%       positive integer scalar (extractStars uses 5)
%     gridSize - Step between samples
%       nonnegative integer scalar; 0 for the default, 20
%
%   Output Arguments
%     noiseSigma - Estimated noise level
%       scalar, in image units, double holding an exact single value;
%       0 for an image too small to sample, 1 if the percentile runs out
%       of samples
%
%   Algorithm
%     Section 2.3 of PlateSolvingAlgorithm.md, noise estimation.
%
%   Porting Notes
%     Port of dsigma (util/dsigma.inc), with the sampling vectorized and
%     the differences in float32, as in the C code. The samples are kept
%     in the C code's row-major order, which the small-sample sum
%     depends on.
%
%   See also kthSmallest, extractStars.

noiseSigma = 0.0;
nx = size(inputImage, 2);
ny = size(inputImage, 1);
if (nx == 1) && (ny == 1)
    return
end

% The grid of samples
if (gridSize <= 0)
    gridSize = 20;
end

stepX = gridSize;
if (stepX > fix(nx/4))
    stepX = fix(nx/4);
end
if (stepX <= 0)
    stepX = 1;
end

stepY = gridSize;
if (stepY > fix(ny/4))
    stepY = fix(ny/4);
end
if (stepY <= 0)
    stepY = 1;
end

% The number of samples
nDiffs = fix((nx - spacing + stepX - 1)/stepX)*fix((ny - spacing + stepY - 1)/stepY);
if (nDiffs <= 1)
    return
end

% The absolute difference between each sample pixel and the pixel spacing
% further along the diagonal, in float32, as fabs of a float subtraction.
% The upper bounds are ny - spacing and nx - spacing: C's 0-based
% "j < ny-sp" is a 1-based inclusive bound of ny-sp, not ny-sp+1, which
% would run past the image. The samples are kept in the C code's
% row-major order: the percentile does not depend on it, but the
% small-sample float32 sum below does.
rows = 1:stepY:(ny - spacing);
cols = 1:stepX:(nx - spacing);
singleImage = single(inputImage);
diffGrid = abs(singleImage(rows, cols) - singleImage(rows+spacing, cols+spacing));
sampleDiffs = reshape(diffGrid', [], 1);

% With few samples, the root mean square: C's float32
% "tot += diff[i] * diff[i]" in order, then sqrt(tot / (float) ndiff),
% stored as float.
if nDiffs <= 10
    sumSquares = single(0);
    for i = 1:nDiffs
        sumSquares = sumSquares + sampleDiffs(i)*sampleDiffs(i);
    end
    noiseSigma = double(single(sqrt(double(sumSquares/single(nDiffs)))));
    return
end

% Otherwise the percentile estimate (see the help), which stars, as
% outliers, do not bias.
nSigmas = 0.7;
noiseSigma = 0.0;
sqrt2 = sqrt(2);
while (noiseSigma == 0.0)
    k = floor(nDiffs*erf(nSigmas/sqrt2));
    % C's 0-based "k >= ndiff": k == ndiff would index one past the end
    % of diff, so it also takes the sigma = 1 fallback.
    if (k >= nDiffs)
        noiseSigma = 1.0;
        break
    end
    % As in C: a double quotient, stored in the float *sigma.
    noiseSigma = double(single(kthSmallest(double(sampleDiffs), k + 1)/(nSigmas*sqrt2)));
    nSigmas = nSigmas + 0.1;
end

end

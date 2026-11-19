function smoothedImage = gaussianSmooth(inputImage, sigma)
% gaussianSmooth  Smooth an image with a Gaussian, in float32.
%
%   smoothedImage = gaussianSmooth(inputImage, sigma) convolves the image
%   with a normalized Gaussian of standard deviation sigma, along the
%   rows and then down the columns. The kernel has 2*ceil(3*sigma) + 1
%   taps; near the edges, the taps outside the image are left out.
%
%   Input Arguments
%     inputImage - The image
%       numeric matrix; rounded to single first
%     sigma - Standard deviation of the Gaussian
%       positive scalar, in pixels
%
%   Output Arguments
%     smoothedImage - The smoothed image
%       double matrix holding exact single values, the size of
%       inputImage
%
%   Algorithm
%     Sections 2.1 and 2.4 of PlateSolvingAlgorithm.md: the smoothing
%     before downsampling, and by the point-spread function.
%
%   Porting Notes
%     Port of dsmooth2 (util/dsmooth.inc), in its float32 arithmetic:
%     each output pixel is a running float32 sum, from 0, of float32
%     products, taken in ascending tap order. This matches the reference
%     build bit for bit because that build uses -ffp-contract=off (no
%     fused multiply-adds; see util/makefile.common). conv2 in double
%     differs by 1-2 float32 ulps on about 8% of pixels, enough to
%     reorder stars of almost equal flux and change the search.
%
%   See also extractStars, findObjectPeaks.

sigma = single(sigma);

% 1. Compute and normalize the kernel, in the C code's precisions:
% kernelSize (C's npix) from ceilf(3.*sigma); neghalfinvvar and dx
% computed in double and stored as float; exp in double of the float
% product, stored as float; a float running total; scale = 1./total,
% stored as float.
kernelSize = 2*ceil(3*double(sigma)) + 1;
halfSize = floor(kernelSize/2);
negHalfInvVar = single(-1.0/(2.0*double(sigma)*double(sigma)));
kernel = zeros(kernelSize, 1, "single");
for i = 0:kernelSize-1
    dx = single(i - 0.5*(kernelSize - 1));
    kernel(i+1) = single(exp(double(dx*dx*negHalfInvVar)));
end
total = single(0);
for i = 1:kernelSize
    total = total + kernel(i);
end
normalizer = single(1/double(total));
kernel = kernel*normalizer;

singleImage = single(inputImage);
[ny, nx] = size(singleImage);      % MATLAB rows = C y, columns = C x

% 2. Convolve in the x direction (along each row): one float32 multiply
% and one float32 add per tap, taps in ascending order. The C loop skips
% taps that fall outside the image; here the image is zero-padded
% instead, which is bit-identical: an out-of-image tap then adds
% 0*kernel = +0, and x + 0 == x exactly in float (the running sum starts
% at +0 and so can never be -0). This avoids a partial-range read and
% write-back on every tap.
padded = zeros(ny, nx + 2*halfSize, "single");
padded(:, halfSize+1:halfSize+nx) = singleImage;
rowSmoothed = zeros(ny, nx, "single");
for k = -halfSize:halfSize
    rowSmoothed = rowSmoothed + padded(:, (halfSize+1+k):(halfSize+k+nx))*kernel(k+halfSize+1);
end

% 3. Convolve in the y direction (down each column), the same way
padded = zeros(ny + 2*halfSize, nx, "single");
padded(halfSize+1:halfSize+ny, :) = rowSmoothed;
smoothed = zeros(ny, nx, "single");
for k = -halfSize:halfSize
    smoothed = smoothed + padded((halfSize+1+k):(halfSize+k+ny), :)*kernel(k+halfSize+1);
end

smoothedImage = double(smoothed);
end

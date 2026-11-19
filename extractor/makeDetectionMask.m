function maskImage = makeDetectionMask(smoothed, limit, psfSigma)
% makeDetectionMask  Mark the pixels near significant pixels.
%
%   maskImage = makeDetectionMask(smoothed, limit, psfSigma) marks every
%   pixel within fix(3*psfSigma) pixels (a square box) of a pixel at or
%   above limit.
%   The marked pixels are grouped into objects by labelObjects.
%
%   Input Arguments
%     smoothed - The PSF-smoothed, background-subtracted image
%       numeric matrix
%     limit - Detection limit
%       scalar, in image units
%     psfSigma - Width of the point-spread function
%       positive scalar, in pixels
%
%   Output Arguments
%     maskImage - The mask
%       double matrix of 0 and 1, the size of smoothed
%
%   Algorithm
%     Sections 2.4 (thresholding) and 2.5 (the mask) of
%     PlateSolvingAlgorithm.md.
%
%   Porting Notes
%     Port of dmask (util/dobjects.c). Marking a (2*box+1)-wide square
%     around each pixel at or above the limit is a binary dilation of the
%     thresholded image with a square, so imdilate gives the same mask;
%     its handling of the image edges matches the C loop's clamping. The
%     box half-width is "int boxsize = 3 * dpsf;": a float product,
%     truncated to an integer (4 for psfSigma 1.5).
%
%   See also labelObjects, extractStars.

boxSize = double(fix(3*single(psfSigma)));
structElement = strel("square", 2*boxSize + 1);
% "~(image < limit)", not "image >= limit": the C code's test is
% "if (image[i] < limit) continue;", which is false for a NaN pixel, so
% NaN pixels (possible in FITS input) count as significant there. The two
% forms only differ for NaN.
maskImage = double(imdilate(~(smoothed < limit), structElement));

end

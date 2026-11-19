function xyz = projectPixelToXyzTan(pixelXY, wcs)
% projectPixelToXyzTan  Convert pixels to unit vectors through a TAN WCS.
%
%   xyz = projectPixelToXyzTan(pixelXY, wcs) projects pixel positions
%   onto the sky. It applies projectPixelToIwcTan and then
%   projectIwcToXyzTan, and is the inverse of projectXyzToPixelTan.
%
%   Input Arguments
%     pixelXY - Pixel positions
%       N-by-2 double, [x y] per row
%     wcs - TAN WCS
%       struct with fields crval (1-by-2, degrees), crpix (1-by-2), cd
%       (2-by-2) and, optionally, sin (true for a SIN projection)
%
%   Output Arguments
%     xyz - Unit vectors
%       N-by-3 double, one row per point
%
%   Algorithm
%     Section 6.1 of PlateSolvingAlgorithm.md, the TAN projection.
%
%   Porting Notes
%     Port of tan_pixelxy2xyzarr (util/sip.c).
%
%   See also projectXyzToPixelTan, computeFieldCenterAndRadius.

xyz = projectIwcToXyzTan(projectPixelToIwcTan(pixelXY, wcs), wcs);

end

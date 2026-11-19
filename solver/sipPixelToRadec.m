function [raDeg, decDeg] = sipPixelToRadec(sip, pixelX, pixelY)
% sipPixelToRadec  Convert pixels to RA and Dec through a TAN-SIP WCS.
%
%   [raDeg, decDeg] = sipPixelToRadec(sip, pixelX, pixelY) projects
%   image pixel positions onto the sky: the SIP A and B terms take each
%   pixel to its undistorted position (applySipDistortion), which the
%   TAN projection then takes to the sky.
%
%   Input Arguments
%     sip - TAN-SIP WCS
%       sip_t struct with fields wcstan (crval, crpix, cd), a_order,
%       b_order, a and b
%     pixelX, pixelY - Image pixel positions
%       N-by-1 double
%
%   Output Arguments
%     raDeg, decDeg - Right ascension and declination
%       N-by-1 double
%       In degrees.
%
%   Algorithm
%     Sections 6.1 and 6.4 of PlateSolvingAlgorithm.md: the TAN
%     projection and the SIP distortion model.
%
%   Porting Notes
%     Port of sip_pixelxy2radec (util/sip.c).
%
%   See also sipRadecToPixel, applySipDistortion, projectPixelToXyzTan.

[U, V] = applySipDistortion(sip, pixelX, pixelY);
xyz = projectPixelToXyzTan([U, V], sip.wcstan);
[raDeg, decDeg] = xyzToRadec(xyz);

end

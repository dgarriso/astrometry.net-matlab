function [pixelX, pixelY, ok] = sipRadecToPixel(sip, raDeg, decDeg)
% sipRadecToPixel  Convert RA and Dec to pixels through a TAN-SIP WCS.
%
%   [pixelX, pixelY, ok] = sipRadecToPixel(sip, raDeg, decDeg) projects
%   sky positions onto the image: the TAN projection takes each one to
%   an undistorted pixel position, and the SIP AP and BP terms take
%   that to the image pixel (removeSipDistortion).
%
%   Input Arguments
%     sip - TAN-SIP WCS
%       sip_t struct with fields wcstan (crval, crpix, cd), ap_order,
%       bp_order, ap and bp
%     raDeg, decDeg - Right ascension and declination
%       N-by-1 double
%       In degrees.
%
%   Output Arguments
%     pixelX, pixelY - Image pixel positions
%       N-by-1 double
%     ok - Projection succeeded
%       N-by-1 logical
%       false for a point on the far side of the sky (see
%       projectXyzToPixelTan).
%
%   Algorithm
%     Sections 6.1 and 6.4 of PlateSolvingAlgorithm.md: the TAN
%     projection and the SIP distortion model.
%
%   Porting Notes
%     Port of sip_radec2pixelxy (util/sip.c).
%
%   See also sipPixelToRadec, removeSipDistortion, projectXyzToPixelTan.

xyz = radecToXyz(raDeg, decDeg);
[pixelXY, ok] = projectXyzToPixelTan(xyz, sip.wcstan);
[pixelX, pixelY] = removeSipDistortion(sip, pixelXY(:, 1), pixelXY(:, 2));

end

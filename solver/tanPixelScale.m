function scale = tanPixelScale(tanWcs)
% tanPixelScale  Pixel scale of a TAN WCS, in arcseconds per pixel.
%
%   scale = tanPixelScale(tanWcs) is sqrt(|det(CD)|), converted from
%   degrees to arcseconds.
%
%   Input Arguments
%     tanWcs - TAN WCS
%       struct with a 2-by-2 cd field, in degrees per pixel
%       For a SIP solution, pass its wcstan field.
%
%   Output Arguments
%     scale - Pixel scale
%       double scalar
%       In arcseconds per pixel.
%
%   Porting Notes
%     Port of tan_pixel_scale (util/sip.c).
%
%   See also verifyHit, tweakWcs, refineSipWcs.

cdMatrix = tanWcs.cd;
detCd = cdMatrix(1, 1)*cdMatrix(2, 2) - cdMatrix(1, 2)*cdMatrix(2, 1);
arcsecPerDeg = 3600;
scale = sqrt(abs(detCd))*arcsecPerDeg;
end

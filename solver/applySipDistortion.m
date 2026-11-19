function [X, Y] = applySipDistortion(sip, x, y)
% applySipDistortion  Apply the SIP A and B terms to pixel positions.
%
%   [X, Y] = applySipDistortion(sip, x, y) takes image pixel positions
%   to their undistorted positions, the ones the TAN projection takes
%   to the sky. This is the pixel-to-sky direction; removeSipDistortion
%   is the sky-to-pixel direction.
%
%   Input Arguments
%     sip - TAN-SIP WCS
%       sip_t struct with fields wcstan.crpix (1-by-2), a_order,
%       b_order, a and b
%       a(p+1, q+1) is the C code's a[p][q].
%     x, y - Image pixel positions
%       N-by-1 double
%
%   Output Arguments
%     X, Y - Undistorted pixel positions
%       N-by-1 double
%
%   Algorithm
%     Section 6.4 of PlateSolvingAlgorithm.md, the SIP distortion
%     model.
%
%   Porting Notes
%     Port of sip_pixel_distortion and sip_calc_distortion
%     (util/sip.c). The C code calls this "applying the forward SIP
%     distortion", which is why the name says "apply" although the
%     result is the undistorted position.
%
%   See also removeSipDistortion, sipPixelToRadec, evalSipPoly.

u = x - sip.wcstan.crpix(1);
v = y - sip.wcstan.crpix(2);

fUV = evalSipPoly(sip.a, sip.a_order, u, v);
gUV = evalSipPoly(sip.b, sip.b_order, u, v);

X = u + fUV + sip.wcstan.crpix(1);
Y = v + gUV + sip.wcstan.crpix(2);

end

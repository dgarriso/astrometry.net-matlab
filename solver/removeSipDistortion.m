function [X, Y] = removeSipDistortion(sip, x, y)
% removeSipDistortion  Apply the SIP AP and BP terms to pixel positions.
%
%   [X, Y] = removeSipDistortion(sip, x, y) takes undistorted pixel
%   positions, as the TAN projection gives them, to image pixel
%   positions. This is the sky-to-pixel direction, the reverse of
%   applySipDistortion.
%
%   Input Arguments
%     sip - TAN-SIP WCS
%       sip_t struct with fields wcstan.crpix (1-by-2), ap_order,
%       bp_order, ap and bp
%       ap(p+1, q+1) is the C code's ap[p][q].
%     x, y - Undistorted pixel positions
%       N-by-1 double
%
%   Output Arguments
%     X, Y - Image pixel positions
%       N-by-1 double
%
%   Algorithm
%     Section 6.4 of PlateSolvingAlgorithm.md, the SIP distortion
%     model.
%
%   Porting Notes
%     Port of sip_pixel_undistortion and sip_calc_inv_distortion
%     (util/sip.c). The C code applies these only when
%     has_distortions(sip), which tests a_order >= 0 and so is always
%     true; this port always evaluates the polynomial. With order 0
%     and zero coefficients (a solution without SIP terms), X and Y
%     equal x and y.
%
%   See also applySipDistortion, sipRadecToPixel, evalSipPoly.

u = x - sip.wcstan.crpix(1);
v = y - sip.wcstan.crpix(2);

fUV = evalSipPoly(sip.ap, sip.ap_order, u, v);
gUV = evalSipPoly(sip.bp, sip.bp_order, u, v);

X = u + fUV + sip.wcstan.crpix(1);
Y = v + gUV + sip.wcstan.crpix(2);

end

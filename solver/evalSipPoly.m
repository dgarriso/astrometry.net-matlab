function total = evalSipPoly(coefficients, order, u, v)
% evalSipPoly  Evaluate a SIP distortion polynomial.
%
%   total = evalSipPoly(coefficients, order, u, v) is the sum over
%   p + q <= order of coefficients(p+1, q+1) .* u.^p .* v.^q, the
%   polynomial of each SIP term (A, B, AP or BP).
%
%   Input Arguments
%     coefficients - Polynomial coefficients
%       (order+1)-by-(order+1) double
%       coefficients(p+1, q+1) is the C code's coeffs[p][q].
%     order - Polynomial order
%       nonnegative integer scalar
%     u, v - Pixel offsets from CRPIX
%       N-by-1 double
%
%   Output Arguments
%     total - Polynomial values
%       N-by-1 double
%
%   Algorithm
%     Section 6.4 of PlateSolvingAlgorithm.md, the SIP distortion
%     model.
%
%   Porting Notes
%     The polynomial of sip_calc_distortion and sip_calc_inv_distortion
%     (util/sip.c), vectorized over the points.
%
%   See also applySipDistortion, removeSipDistortion.

total = zeros(size(u));
for p = 0:order
    for q = 0:(order - p)
        coefficient = coefficients(p+1, q+1);
        if coefficient ~= 0
            total = total + coefficient*(u.^p).*(v.^q);
        end
    end
end
end

function [wcs, scale] = fitTanWcs(starXYZ, fieldXY, weights, crpix, tanInput)
% fitTanWcs  Fit a TAN WCS to matched star positions.
%
%   [wcs, scale] = fitTanWcs(starXYZ, fieldXY, weights, crpix, tanInput)
%   fits the TAN WCS that best maps the sky positions starXYZ to the
%   pixel positions fieldXY. It is a closed-form fit, not an iterative
%   one, and it cannot fail:
%     1. Subtract the weighted centroid of the pixel positions.
%     2. Project the stars onto the plane tangent at their centroid
%        (or, with crpix and tanInput, at the sky position of crpix).
%     3. Subtract the centroid of the projected positions.
%     4. Take the SVD of the 2-by-2 cross-covariance; the rotation is
%        R = V*U'.
%     5. The scale is sqrt(projected variance / pixel variance), in
%        degrees per pixel, and CD = R*scale.
%     6. Set CRPIX and CRVAL from the centroids.
%
%   Input Arguments
%     starXYZ - Sky positions
%       N-by-3 double, unit vectors
%     fieldXY - Pixel positions
%       N-by-2 double, in the same order
%     weights - Weight of each pair
%       N-by-1 double, or [] for equal weights (optional)
%     crpix, tanInput - Fixed reference pixel
%       1-by-2 double and a tan_t struct, or [] and omitted (optional)
%       Given together, CRPIX stays at crpix and the tangent point is
%       moved to it, starting from tanInput.
%
%   Output Arguments
%     wcs - The fit
%       tan_t struct with fields crval, crpix, cd, imagew, imageh and
%       sin; imagew, imageh and sin are 0, 0 and false, or tanInput's
%     scale - Pixel scale of the fit
%       double scalar, in degrees per pixel (not arcseconds)
%
%   Algorithm
%     Section 6.2 of PlateSolvingAlgorithm.md, the initial fit:
%     closed-form orthogonal Procrustes.
%
%   Porting Notes
%     Port of fit_tan_wcs_solve (util/fit-wcs.c), which fit_tan_wcs and
%     fit_tan_wcs_move_tangent_point_weighted both call. The SVD uses
%     the same U*S*V' convention as GSL's gsl_linalg_SV_decomp. Called
%     for every matching quad, so it has no arguments block, and
%     fitTanWcsBatch does the same fit for many quads at once. For the
%     crpix case the C code does not return a scale; this returns the
%     same variance-ratio scale for both cases.
%
%     Known divergence: with exactly 2 pairs the cross-covariance is
%     rank-1, so whether R comes out mirrored depends on the sign
%     choice of the SVD. GSL's choice follows rounding noise and is not
%     reproduced here, so a fixed-CRPIX tweak step with 2 matches can
%     differ from solve-field (AN_Investigations/svd_sign_2026-10-22).
%
%   See also fitTanWcsBatch, fitSipWcs, projectToTangentPlane.

if nargin < 3
    weights = [];
end
if nargin < 4
    crpix = [];
end
if nargin < 5
    tanInput = struct([]);
end

if ~isempty(crpix) && ~isequal(size(crpix), [1 2])
    error("fitTanWcs:usage", "crpix must be 1x2 double or [].");
end

nStars = size(starXYZ, 1);
haveTanInput = ~isempty(crpix) && ~isempty(fieldnames(tanInput));

if isempty(weights)
    w = ones(nStars, 1);
else
    w = weights;
end
totalWeight = sum(w);

% -- 1. Subtract the weighted centroid of the pixel positions ------------
fieldCenter = (w'*fieldXY)/totalWeight;
fieldRel = fieldXY - fieldCenter;

% -- 2. Project the stars onto the tangent plane, at their centroid or at
% the sky position of crpix -------------------------------------------
if haveTanInput
    crpixXyz = projectPixelToXyzTan(crpix, tanInput);
    projected = projectToTangentPlane(starXYZ, crpixXyz, true);
else
    starCenter = (w'*starXYZ)/totalWeight;
    starCenter = starCenter/norm(starCenter);
    projected = projectToTangentPlane(starXYZ, starCenter, true);
end

% -- 3. Subtract the centroid of the projected positions -----------------
projCenter = (w'*projected)/totalWeight;
projected = projected - projCenter;

% -- 4. The rotation, from the SVD of the 2x2 cross-covariance ------------
covariance = fieldRel'*projected;  % covariance(j,k) = sum_i fieldRel(i,j)*projected(i,k)
[U, ~, V] = svd(covariance);
R = V*U';

% -- 5. The scale, from the ratio of the variances (not from the singular
% values), and CD = R*scale ---------------------------------------------
projVar = sum(w.*sum(projected.^2, 2));
fieldVar = sum(w.*sum(fieldRel.^2, 2));
scale = sqrt(projVar/fieldVar);
scale = rad2deg(scale);

% -- 6. CRPIX and CRVAL --------------------------------------------------
if haveTanInput
    wcs = tanInput;
else
    wcs = struct("crval", [0 0], "crpix", [0 0], "cd", zeros(2), ...
        "imagew", 0, "imageh", 0, "sin", false);
end
wcs.cd = R*scale;

if haveTanInput
    % CRPIX is fixed at the caller-supplied point.
    wcs.crpix = crpix;
    % CRVAL, for now, at the sky position of crpix through tanInput: the
    % crpixXyz computed above.
    [crvalRa, crvalDec] = xyzToRadec(crpixXyz);
    wcs.crval = [crvalRa, crvalDec];
    % Then move CRVAL so that the pixel centroid maps to the projected
    % centroid.
    iwc = projectPixelToIwcTan(fieldCenter, wcs);
    dxy = rad2deg(projCenter) - iwc;
    dxyz = projectIwcToXyzTan(dxy, wcs);
    [dRa, dDec] = xyzToRadec(dxyz);
    wcs.crval = [dRa, dDec];
else
    wcs.crpix = fieldCenter;
    [starCenterRa, starCenterDec] = xyzToRadec(starCenter);
    wcs.crval = [starCenterRa, starCenterDec];
end

end

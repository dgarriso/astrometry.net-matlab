function [pixelXY, ok] = projectXyzToPixelTan(xyz, wcs)
% projectXyzToPixelTan  Convert unit vectors to pixels through a TAN WCS.
%
%   [pixelXY, ok] = projectXyzToPixelTan(xyz, wcs) projects sky
%   positions onto the image: the gnomonic projection about CRVAL, then
%   the inverse of the CD matrix, then the offset by CRPIX. The inverse
%   of projectPixelToXyzTan.
%
%   Input Arguments
%     xyz - Unit vectors
%       N-by-3 double, one row per point
%     wcs - TAN WCS
%       struct with fields crval (1-by-2, degrees), crpix (1-by-2) and
%       cd (2-by-2)
%
%   Output Arguments
%     pixelXY - Pixel positions
%       N-by-2 double, [x y] per row
%       NaN where ok is false.
%     ok - Projection succeeded
%       N-by-1 logical
%       false for a point on the far side of the sky from CRVAL
%       (s . r <= 0), which has no gnomonic projection.
%
%   Algorithm
%     Section 6.1 of PlateSolvingAlgorithm.md, the TAN projection.
%
%   Porting Notes
%     Port of tan_xyzarr2pixelxy (util/sip.c), with the projection of
%     star_coords (include/astrometry/starutil.inc) inline; see
%     projectToTangentPlane for the general form. The CD matrix is
%     inverted with the explicit 2-by-2 formula of invert_2by2_arr
%     (util/mathutil.c), not inv, so the results match the C code
%     exactly. The exact-pole branches are ported although a fitted
%     WCS never lands exactly on a pole.
%
%   See also projectPixelToXyzTan, projectToTangentPlane, sipRadecToPixel.

nPoints = size(xyz, 1);
pixelXY = nan(nPoints, 2);

r = radecToXyz(wcs.crval(1), wcs.crval(2));

sDotR = xyz*r(:);   % s . r for every point
ok = sDotR > 0;
if ~any(ok)
    return;
end

if r(3) >= 1.0
    % North pole (the C code's exact-equality branch).
    invZ = 1.0./xyz(:, 3);
    x = xyz(:, 1).*invZ;
    y = xyz(:, 2).*invZ;
elseif r(3) <= -1.0
    % South pole.
    invZ = 1.0./xyz(:, 3);
    x = -xyz(:, 1).*invZ;
    y = xyz(:, 2).*invZ;
else
    % As projectToTangentPlane: eta toward increasing RA, xi = r cross
    % eta toward increasing Dec.
    etaX = -r(2);
    etaY = r(1);
    etaNorm = hypot(etaX, etaY);
    etaX = etaX/etaNorm;
    etaY = etaY/etaNorm;
    xiX = -r(3)*etaY;
    xiY = r(3)*etaX;
    xiZ = r(1)*etaY - r(2)*etaX;

    x = xyz(:, 1)*etaX + xyz(:, 2)*etaY;
    y = xyz(:, 1)*xiX + xyz(:, 2)*xiY + xyz(:, 3)*xiZ;

    % TAN scaling: star_coords' "tangent" branch. This function is
    % TAN-only, so the SIN branch is not needed.
    x = x./sDotR;
    y = y./sDotR;
end

% Intermediate world coords, radians -> degrees (tan_xyzarr2iwc).
iwcX = rad2deg(x);
iwcY = rad2deg(y);

% Invert CD with invert_2by2_arr's closed-form 2x2 formula, not inv, so
% the result matches the C code bit for bit.
cdMatrix = wcs.cd;
detCd = cdMatrix(1, 1)*cdMatrix(2, 2) - cdMatrix(1, 2)*cdMatrix(2, 1);
cdInverse = [cdMatrix(2, 2), -cdMatrix(1, 2); -cdMatrix(2, 1), cdMatrix(1, 1)]/detCd;

U = cdInverse(1, 1)*iwcX + cdInverse(1, 2)*iwcY;
V = cdInverse(2, 1)*iwcX + cdInverse(2, 2)*iwcY;

pixelXY = [U+wcs.crpix(1), V+wcs.crpix(2)];
if ~all(ok)
    pixelXY(~ok, :) = NaN;
end

end

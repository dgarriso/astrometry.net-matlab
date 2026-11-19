function [xy, ok] = projectToTangentPlane(starXYZ, r, tangent)
% projectToTangentPlane  Project unit vectors onto the plane tangent at
%   a point.
%
%   [xy, ok] = projectToTangentPlane(starXYZ, r, tangent) projects
%   points on the unit sphere onto the plane tangent to the sphere at
%   the unit vector r: the gnomonic (TAN) projection if tangent is
%   true, the orthographic (SIN) projection if it is false. x points
%   toward increasing RA and y toward increasing Dec.
%
%   Input Arguments
%     starXYZ - Unit vectors to project
%       N-by-3 double, one row per point
%     r - Center of the projection
%       1-by-3 double, a unit vector
%     tangent - Projection type
%       logical scalar
%       true for TAN (divide by s . r), false for SIN.
%
%   Output Arguments
%     xy - Tangent-plane positions
%       N-by-2 double, [x y] per row
%       In radians. NaN where ok is false.
%     ok - Projection succeeded
%       N-by-1 logical
%       false for a point on the far side of the sky from r
%       (s . r <= 0).
%
%   Algorithm
%     Section 6.1 of PlateSolvingAlgorithm.md, the TAN projection.
%
%   Porting Notes
%     Port of star_coords (include/astrometry/starutil.inc), vectorized
%     over the points. fitTanWcs projects about points other than
%     CRVAL, which is why this general form exists alongside
%     projectXyzToPixelTan. The C callers assert that ok is true; this
%     returns it so a caller can check.
%
%   See also projectXyzToPixelTan, fitTanWcs.

nStars = size(starXYZ, 1);
xy = nan(nStars, 2);

sDotR = starXYZ*r(:);   % s . r for every point
ok = sDotR > 0;
if ~any(ok)
    return;
end

if r(3) >= 1.0
    % North pole.
    invZ = 1.0./starXYZ(:, 3);
    if tangent
        x = starXYZ(:, 1).*invZ;
        y = starXYZ(:, 2).*invZ;
    else
        x = starXYZ(:, 1);
        y = starXYZ(:, 2);
    end
elseif r(3) <= -1.0
    % South pole.
    invZ = 1.0./starXYZ(:, 3);
    if tangent
        x = -starXYZ(:, 1).*invZ;
        y = starXYZ(:, 2).*invZ;
    else
        x = -starXYZ(:, 1);
        y = starXYZ(:, 2);
    end
else
    % eta: perpendicular to r, direction of increasing RA (eta_z = 0).
    etaX = -r(2);
    etaY = r(1);
    etaNorm = hypot(etaX, etaY);
    etaX = etaX/etaNorm;
    etaY = etaY/etaNorm;
    % xi = r cross eta, pointing northwards (increasing Dec).
    xiX = -r(3)*etaY;
    xiY = r(3)*etaX;
    xiZ = r(1)*etaY - r(2)*etaX;

    x = starXYZ(:, 1)*etaX + starXYZ(:, 2)*etaY;
    y = starXYZ(:, 1)*xiX + starXYZ(:, 2)*xiY + starXYZ(:, 3)*xiZ;

    if tangent
        x = x./sDotR;
        y = y./sDotR;
    end
end

xy = [x, y];
xy(~ok, :) = NaN;

end

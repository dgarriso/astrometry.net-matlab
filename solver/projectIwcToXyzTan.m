function xyz = projectIwcToXyzTan(iwc, wcs)
% projectIwcToXyzTan  Convert intermediate world coordinates to unit
%   vectors.
%
%   xyz = projectIwcToXyzTan(iwc, wcs) projects tangent-plane positions
%   back onto the unit sphere about the WCS reference point CRVAL: the
%   inverse gnomonic (TAN) projection, or the inverse orthographic (SIN)
%   projection if wcs.sin is true. The second half of
%   projectPixelToXyzTan; see projectPixelToIwcTan for the first.
%
%   Input Arguments
%     iwc - Intermediate world coordinates
%       N-by-2 double
%       In degrees.
%     wcs - TAN WCS
%       struct with fields crval (1-by-2, degrees) and, optionally, sin
%       (true for a SIN projection; absent or false means TAN)
%
%   Output Arguments
%     xyz - Unit vectors
%       N-by-3 double, one row per point
%
%   Algorithm
%     Section 6.1 of PlateSolvingAlgorithm.md, the TAN projection.
%
%   Porting Notes
%     Port of tan_iwc2xyzarr (util/sip.c).
%
%   See also projectPixelToIwcTan, projectPixelToXyzTan.

nPoints = size(iwc, 1);

% The C code's "mysterious factor of -1" on x.
x = -deg2rad(iwc(:, 1));
y = deg2rad(iwc(:, 2));

r = radecToXyz(wcs.crval(1), wcs.crval(2));
rx = r(1);
ry = r(2);
rz = r(3);

% i: the tangent plane's x axis, perpendicular to r with i_z = 0 (at a
% pole, where that is undefined, the C code's fixed (-1, 0, 0)).
if rz >= 1.0 || rz <= -1.0
    ix = -1.0;
    iy = 0.0;
else
    ix = ry;
    iy = -rx;
    normI = hypot(ix, iy);
    ix = ix/normI;
    iy = iy/normI;
end

% j = i cross r: the tangent plane's y axis.
jx = iy*rz;
jy = -ix*rz;
jz = ix*ry - iy*rx;
normJ = sqrt(jx^2 + jy^2 + jz^2);
jx = jx/normJ;
jy = jy/normJ;
jz = jz/normJ;

% The point is x*i + y*j plus r: scaled by 1 and normalized for TAN, or
% by sqrt(1 - x^2 - y^2), which keeps it on the sphere, for SIN.
isSin = isfield(wcs, "sin") && wcs.sin;
if isSin
    rFrac = sqrt(1.0 - (x.^2 + y.^2));
    xyz = [ix*x+jx*y+rx*rFrac, iy*x+jy*y+ry*rFrac, jz*y+rz*rFrac];
else
    xyz = [ix*x+jx*y+rx*ones(nPoints, 1), iy*x+jy*y+ry*ones(nPoints, 1), jz*y+rz*ones(nPoints, 1)];
    xyz = xyz./vecnorm(xyz, 2, 2);
end
end

function xyz = healpixToXyz(healpix, nSide, dx, dy)
% healpixToXyz  Unit vector of a point within a healpix pixel.
%
%   xyz = healpixToXyz(healpix, nSide, dx, dy) is the point at
%   fractional position (dx, dy) within healpix pixel healpix, at
%   resolution nSide, as a unit vector. (0, 0) and (1, 1) are opposite
%   corners of the pixel. The inverse of xyzToHealpix.
%
%   Input Arguments
%     healpix - Healpix pixel number
%       nonnegative integer scalar, less than 12*nSide^2
%     nSide - Healpix resolution
%       positive integer scalar
%     dx, dy - Position within the pixel
%       scalars in [0, 1]
%
%   Output Arguments
%     xyz - Unit vector
%       1-by-3 double
%
%   Algorithm
%     Section 4.2 of PlateSolvingAlgorithm.md, healpix tiling.
%
%   Porting Notes
%     Port of healpix_to_xyzarr, healpix_to_xyz and the static helper
%     hp_to_xyz (util/healpix.c), branch for branch: the pixel number
%     is split into its base pixel (0-11) and sub-pixel (x, y), and the
%     point is projected with the equatorial or the polar-cap formula,
%     depending on where (dx, dy) falls.
%
%   See also xyzToHealpix, healpixDistanceToXyz.

[baseHp, baseX, baseY] = healpixDecomposeXY(healpix, nSide);

% Position within the base pixel, in sub-pixel units.
x = baseX + dx;
y = baseY + dy;

% A point in a polar base pixel (0-3 north, 8-11 south) lies in the
% polar cap if it is past the pixel's diagonal x + y = nSide; every other
% point uses the equatorial formula.
equatorial = true;
zSign = 1.0;

isNorthPolar = (baseHp <= 3);
isSouthPolar = (baseHp >= 8);

if isNorthPolar && ((x + y) > nSide)
    equatorial = false;
    zSign = 1.0;
end
if isSouthPolar && ((x + y) < nSide)
    equatorial = false;
    zSign = -1.0;
end

if equatorial
    % z and phi are linear in x and y within the base pixel; the offsets
    % place the base pixel in its row (north, equator, south).
    zOffset = 0;
    phiOffset = 0;
    x = x/nSide;
    y = y/nSide;

    if baseHp <= 3
        phiOffset = 1.0;
    elseif baseHp <= 7
        zOffset = -1.0;
        baseHp = baseHp - 4;
    elseif baseHp <= 11
        phiOffset = 1.0;
        zOffset = -2.0;
        baseHp = baseHp - 8;
    else
        error("healpixToXyz:badBighp", "bighp %d out of range 0-11.", baseHp);
    end

    z = 2.0/3.0*(x + y + zOffset);
    phi = pi/4*(x - y + phiOffset + 2*baseHp);

else
    % Polar cap. The south cap is the north cap mirrored: swap x and y
    % and measure them from the opposite corner.
    if zSign == -1.0
        temp = x;
        x = y;
        y = temp; % swap_double(&x, &y)
        x = nSide - x;
        y = nSide - y;
    end

    % phiT: the azimuth within the base pixel's quarter of the cap.
    if (y == nSide) && (x == nSide)
        phiT = 0.0;
    else
        phiT = pi*(nSide - y)/(2.0*((nSide - x) + (nSide - y)));
    end

    if phiT < pi/4
        z = 1.0 - (pi*(nSide - x)/((2.0*phiT - pi)*nSide))^2/3.0;
    else
        z = 1.0 - (pi*(nSide - y)/(2.0*phiT*nSide))^2/3.0;
    end
    z = z*zSign;

    if isSouthPolar
        phi = pi/2.0*(baseHp - 8) + phiT;
    else
        phi = pi/2.0*baseHp + phiT;
    end
end

if phi < 0.0
    phi = phi + 2*pi;
end

% From (z, phi) on the sphere to a unit vector.
radius = sqrt(1.0 - z*z);
xyz = [radius*cos(phi), radius*sin(phi), z];

end

function [baseHp, x, y] = healpixDecomposeXY(fineHp, nSide)
% healpixDecomposeXY  Split a healpix pixel number into its parts.
%   [baseHp, x, y] = healpixDecomposeXY(fineHp, nSide) splits pixel
%   fineHp (0 <= fineHp < 12*nSide^2) into its base pixel baseHp (0-11)
%   and its sub-pixel coordinates x and y (0 <= x, y < nSide).
%
%   Port of healpix_decompose_xy (util/healpix.c).

baseHp = floor(fineHp/(nSide*nSide));
localHp = mod(fineHp, nSide*nSide);
x = floor(localHp/nSide);
y = mod(localHp, nSide);

end

function [fineHp, dx, dy] = xyzToHealpix(xyz, nSide)
% xyzToHealpix  The healpix pixel that contains a point.
%
%   [fineHp, dx, dy] = xyzToHealpix(xyz, nSide) is the number of the
%   healpix pixel, at resolution nSide, that contains the point xyz,
%   and the point's fractional position (dx, dy) within it. The inverse
%   of healpixToXyz.
%
%   Input Arguments
%     xyz - The point
%       1-by-3 double, a unit vector
%     nSide - Healpix resolution
%       positive integer scalar
%
%   Output Arguments
%     fineHp - Healpix pixel number
%       nonnegative integer scalar
%     dx, dy - Position within the pixel
%       scalars in [0, 1]
%
%   Algorithm
%     Section 4.2 of PlateSolvingAlgorithm.md, healpix tiling.
%
%   Porting Notes
%     Port of xyzarrtohealpix, xyztohealpix, xyztohealpixf and the
%     static helper xyztohp (util/healpix.c), branch for branch: the
%     point is converted to cylindrical coordinates, and the base pixel
%     (0-11) and sub-pixel (x, y) are solved for in the polar cap
%     (|z| >= 2/3) or in the equatorial belt. The C code wraps a
%     possibly negative "%" result with "((... % 4) + 4) % 4"; MATLAB's
%     mod is never negative for a positive divisor, so mod(..., 4) does
%     the same.
%
%   See also healpixToXyz, healpixDistanceToXyz.

vx = xyz(1);
vy = xyz(2);
vz = xyz(3);

twoThirds = 2.0/3.0;
twoPi = 2.0*pi;
halfPi = 0.5*pi;

% phi: the azimuth, in [0, 2*pi); phiT: its offset within its quarter of
% the sky.
phi = atan2(vy, vx);
if phi < 0.0
    phi = phi + twoPi;
end
phiT = mod(phi, halfPi);

if (vz >= twoThirds) || (vz <= -twoThirds)
    % North or south polar cap.
    north = (vz >= twoThirds);
    if north
        zSign = 1.0;
    else
        zSign = -1.0;
    end

    % kx and ky: the distances from the quarter's two edges, in sub-pixel
    % units, which grow from 0 at the pole.
    root = (1.0 - vz*zSign)*3.0*(nSide*(2.0*phiT - pi)/pi)^2;
    if root <= 0.0
        kx = 0.0;
    else
        kx = sqrt(root);
    end

    root = (1.0 - vz*zSign)*3.0*(nSide*2.0*phiT/pi)^2;
    if root <= 0.0
        ky = 0.0;
    else
        ky = sqrt(root);
    end

    if north
        posX = nSide - kx;
        posY = nSide - ky;
    else
        posX = ky;
        posY = kx;
    end

    x = min(nSide - 1, floor(posX));
    y = min(nSide - 1, floor(posY));
    dx = posX - x;
    dy = posY - y;

    % The quarter of the sky gives the base pixel around the pole.
    sector = (phi - phiT)/halfPi;
    offset = mod(round(sector), 4);
    column = offset;

    if north
        baseHp = column;
    else
        baseHp = 8 + column;
    end

else
    % Equatorial belt. (healpixToXyz splits equatorial from polar per
    % pixel, not here.) z and the azimuth within the quarter, both
    % scaled to [0, 1], give the position on the diagonal grid of the
    % belt's base pixels.
    zUnits = (vz + twoThirds)/(4.0/3.0);
    phiUnits = phiT/halfPi;
    u1 = zUnits + phiUnits;
    u2 = zUnits - phiUnits + 1.0;
    posX = u1*nSide;
    posY = u2*nSide;

    sector = (phi - phiT)/halfPi;
    offset = mod(round(sector), 4);

    % Which of the quarter's base pixels the position falls in: north,
    % one of the two equatorial ones, or south.
    if posX >= nSide
        posX = posX - nSide;
        if posY >= nSide
            posY = posY - nSide;
            baseHp = offset;
        else
            baseHp = mod(offset + 1, 4) + 4;
        end
    else
        if posY >= nSide
            posY = posY - nSide;
            baseHp = offset + 4;
        else
            baseHp = 8 + offset;
        end
    end

    x = max(0, min(nSide - 1, floor(posX)));
    dx = posX - x;
    y = max(0, min(nSide - 1, floor(posY)));
    dy = posY - y;
end

fineHp = healpixComposeXY(baseHp, x, y, nSide);

end

function fineHp = healpixComposeXY(baseHp, x, y, nSide)
% healpixComposeXY  Combine a base pixel and sub-pixel into one number.
%   fineHp = healpixComposeXY(baseHp, x, y, nSide) is the healpix pixel
%   number (0 <= fineHp < 12*nSide^2) of sub-pixel (x, y)
%   (0 <= x, y < nSide) of base pixel baseHp (0-11).
%
%   Port of healpix_compose_xy and compose_xy (util/healpix.c).

fineHp = (baseHp*nSide*nSide) + (x*nSide) + y;

end

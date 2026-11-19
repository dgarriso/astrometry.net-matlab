function [distDeg, closestXyz] = healpixDistanceToXyz(healpix, nSide, xyz)
% healpixDistanceToXyz  Angular distance from a point to a healpix pixel.
%
%   [distDeg, closestXyz] = healpixDistanceToXyz(healpix, nSide, xyz)
%   is the smallest angular distance from the point xyz to pixel
%   healpix at resolution nSide, and the closest point of the pixel.
%   The distance is 0 if the point is inside the pixel.
%
%   The search finds the pixel's four corners and takes the two nearest
%   the point. If they share an edge, it bisects along that edge to the
%   point of least distance, to a tolerance of 1e-16 in (dx, dy);
%   otherwise (for example, a point on the far side of the sphere) the
%   nearest corner is the answer.
%
%   Input Arguments
%     healpix - Healpix pixel number
%       nonnegative integer scalar
%     nSide - Healpix resolution
%       positive integer scalar
%     xyz - The point
%       1-by-3 double, a unit vector
%
%   Output Arguments
%     distDeg - Distance to the pixel
%       double scalar
%       In degrees; 0 if xyz is inside the pixel.
%     closestXyz - Closest point of the pixel
%       1-by-3 double, a unit vector
%       xyz itself if distDeg is 0.
%
%   Algorithm
%     Section 4.3 of PlateSolvingAlgorithm.md, picking which index
%     files to search.
%
%   Porting Notes
%     Port of healpix_distance_to_xyz (util/healpix.c), branch for
%     branch. The C code's corner offsets "cdx[i] = i/2" use integer
%     division, so they are ported as floor(i/2).
%
%   See also healpixDistanceToRadec, healpixToXyz, xyzToHealpix.

tolerance = 1e-16;

pointHealpix = xyzToHealpix(xyz, nSide);
if pointHealpix == healpix
    distDeg = 0;
    closestXyz = xyz;
    return
end

% The four corners of the pixel, and their squared distances to xyz.
cornerDx = zeros(1, 4);
cornerDy = zeros(1, 4);
cornerDist2 = zeros(1, 4);
cornerXyz = zeros(4, 3);
for i = 0:3
    cornerDx(i+1) = floor(i/2); % C integer division
    cornerDy(i+1) = mod(i, 2);
    cornerXyz(i+1, :) = healpixToXyz(healpix, nSide, cornerDx(i+1), cornerDy(i+1));
    cornerDist2(i+1) = sum((xyz - cornerXyz(i+1, :)).^2);
end
% cornerOrder(1) and cornerOrder(2) are the two nearest corners.
[sortedDist2, cornerOrder] = sort(cornerDist2, "ascend"); %#ok<ASGLU>

dxA = cornerDx(cornerOrder(1));
dyA = cornerDy(cornerOrder(1));
dist2A = cornerDist2(cornerOrder(1));
dxB = cornerDx(cornerOrder(2));
dyB = cornerDy(cornerOrder(2));
dist2B = cornerDist2(cornerOrder(2));

if ~((dxA == dxB) || (dyA == dyB))
    % The two nearest corners do not share an edge (the C code's "weird
    % configuration", such as a point on the far side of the sphere), so
    % there is no edge to search; the nearest corner is the answer.
    closestXyz = cornerXyz(cornerOrder(1), :);
    distDeg = distsq2degLocal(cornerDist2(cornerOrder(1)));
    return
end

% Bisect the edge from A to B: move the farther end to the midpoint,
% until the ends meet (to the tolerance in dx or dy, along the edge) or
% the midpoint is no nearer than either end.
dist2Mid = 0.0;
midXyz = [0 0 0];
while true
    dxMid = (dxA + dxB)/2.0;
    dyMid = (dyA + dyB)/2.0;
    if (dxA ~= dxB && (abs(dxMid - dxA) < tolerance || abs(dxMid - dxB) < tolerance)) || ...
       (dyA ~= dyB && (abs(dyMid - dyA) < tolerance || abs(dyMid - dyB) < tolerance))
        break
    end
    midXyz = healpixToXyz(healpix, nSide, dxMid, dyMid);
    dist2Mid = sum((xyz - midXyz).^2);
    if (dist2Mid >= dist2A) && (dist2Mid >= dist2B)
        break
    end
    if dist2A < dist2B
        dist2B = dist2Mid;
        dxB = dxMid;
        dyB = dyMid;
    else
        dist2A = dist2Mid;
        dxA = dxMid;
        dyA = dyMid;
    end
end

% Check whether corner A is closer than the point the bisection
% converged to, as the C code does.
dist2A = cornerDist2(cornerOrder(1));
if dist2A < dist2Mid
    dxA = cornerDx(cornerOrder(1)); %#ok<NASGU> unused, as in the C code
    dyA = cornerDy(cornerOrder(1)); %#ok<NASGU>
    midXyz = healpixToXyz(healpix, nSide, cornerDx(cornerOrder(1)), cornerDy(cornerOrder(1)));
    dist2Mid = dist2A;
end

closestXyz = midXyz;
distDeg = distsq2degLocal(dist2Mid);

end

function degrees = distsq2degLocal(dist2)
% distsq2degLocal  Angle of a squared chord length, in degrees.
%   degrees = distsq2degLocal(dist2) converts the squared distance
%   between two unit vectors to the angle between them.
%
%   Port of distsq2deg and distsq2rad (include/astrometry/starutil.inc).
degrees = rad2deg(acos(1.0 - dist2/2.0));
end

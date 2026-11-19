function [distDeg, closestRaDeg, closestDecDeg] = healpixDistanceToRadec(healpix, nSide, raDeg, decDeg)
% healpixDistanceToRadec  Angular distance from a sky position to a
%   healpix pixel.
%
%   [distDeg, closestRaDeg, closestDecDeg] = healpixDistanceToRadec(
%   healpix, nSide, raDeg, decDeg) is the smallest angular distance from
%   (raDeg, decDeg) to pixel healpix at resolution nSide, and the
%   closest point of the pixel. The distance is 0 if the position is
%   inside the pixel. solverEngine uses it to keep only the indexes
%   within Radius of (RA, Dec).
%
%   Input Arguments
%     healpix - Healpix pixel number
%       nonnegative integer scalar
%     nSide - Healpix resolution
%       positive integer scalar
%     raDeg, decDeg - The sky position
%       scalars, in degrees
%
%   Output Arguments
%     distDeg - Distance to the pixel
%       double scalar, in degrees
%     closestRaDeg, closestDecDeg - Closest point of the pixel
%       scalars, in degrees
%
%   Algorithm
%     Section 4.3 of PlateSolvingAlgorithm.md, picking which index
%     files to search.
%
%   Porting Notes
%     Port of healpix_distance_to_radec (util/healpix.c), which
%     index_is_within_range (util/index.c) calls for an index that
%     covers one healpix. An all-sky index (healpix -1) is always in
%     range.
%
%   See also healpixDistanceToXyz, solverEngine.

xyz = radecToXyz(raDeg, decDeg);
[distDeg, closestXyz] = healpixDistanceToXyz(healpix, nSide, xyz);
[closestRaDeg, closestDecDeg] = xyzToRadec(closestXyz);

end

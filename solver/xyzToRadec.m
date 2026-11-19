function [raDeg, decDeg] = xyzToRadec(xyz)
% xyzToRadec  Convert unit vectors to RA and Dec.
%
%   [raDeg, decDeg] = xyzToRadec(xyz) converts points on the unit sphere
%   to sky positions: ra = atan2(y, x), wrapped to [0, 360), and
%   dec = asin(z). The inverse of radecToXyz.
%
%   Input Arguments
%     xyz - Unit vectors
%       N-by-3 double, one row per point
%
%   Output Arguments
%     raDeg, decDeg - Right ascension and declination
%       N-by-1 double
%       In degrees.
%
%   Porting Notes
%     Port of xyzarr2radecdegarr, xyzarr2radecdeg and the functions
%     they call (include/astrometry/starutil.inc).
%
%   See also radecToXyz, sipPixelToRadec.

ra = atan2(xyz(:, 2), xyz(:, 1));
negative = ra < 0;
ra(negative) = ra(negative) + 2*pi;
dec = asin(xyz(:, 3));
raDeg = rad2deg(ra);
decDeg = rad2deg(dec);

end

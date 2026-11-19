function xyz = radecToXyz(raDeg, decDeg)
% radecToXyz  Convert RA and Dec to unit vectors.
%
%   xyz = radecToXyz(raDeg, decDeg) converts sky positions to points on
%   the unit sphere. The inverse of xyzToRadec.
%
%   Input Arguments
%     raDeg, decDeg - Right ascension and declination
%       numeric arrays of N elements each, any shape
%       In degrees.
%
%   Output Arguments
%     xyz - Unit vectors
%       N-by-3 double, one row per point
%
%   Porting Notes
%     Port of radecdeg2xyzarr and radec2xyzarr
%     (include/astrometry/starutil.inc).
%
%   See also xyzToRadec.

ra = deg2rad(raDeg(:));
dec = deg2rad(decDeg(:));
cosDec = cos(dec);
xyz = [cosDec.*cos(ra), cosDec.*sin(ra), sin(dec)];

end

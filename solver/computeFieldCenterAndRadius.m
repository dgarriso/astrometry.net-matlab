function [center, radius, radiusDeg] = computeFieldCenterAndRadius(wcs, field)
% computeFieldCenterAndRadius  Center and radius of the field on the sky.
%
%   [center, radius, radiusDeg] = computeFieldCenterAndRadius(wcs,
%   field) projects the center of the field's star bounding box and its
%   lower-left corner through a fitted TAN WCS. The center, and the
%   distance from it to the corner, describe the circle of sky that
%   verification draws index stars from.
%
%   Input Arguments
%     wcs - TAN WCS
%       tan_t struct, as fitTanWcs returns it
%     field - The field
%       struct from preprocessField, with fields fieldMinX, fieldMaxX,
%       fieldMinY and fieldMaxY
%
%   Output Arguments
%     center - Field center
%       1-by-3 double, a unit vector
%     radius - Field radius as a chord length
%       double scalar
%       The straight-line distance between the unit vectors of the
%       center and the corner (the C code's mo->radius).
%     radiusDeg - Field radius as an angle
%       double scalar, in degrees (mo->radius_deg)
%
%   Algorithm
%     Section 5.6 of PlateSolvingAlgorithm.md, matching radius.
%
%   Porting Notes
%     Port of set_center_and_radius (solver/solver.c), which runs right
%     after the TAN fit of each matching quad.
%
%   See also projectPixelToXyzTan, verifyHit, fitTanWcsBatch.

centerX = 0.5*(field.fieldMinX + field.fieldMaxX);
centerY = 0.5*(field.fieldMinY + field.fieldMaxY);
cornerX = field.fieldMinX;
cornerY = field.fieldMinY;

center = projectPixelToXyzTan([centerX, centerY], wcs);
cornerXyz = projectPixelToXyzTan([cornerX, cornerY], wcs);

% The radius is the distance from the center to a corner.
radius = norm(center - cornerXyz);
radiusDeg = distToDeg(radius);

end

function degrees = distToDeg(dist)
% distToDeg  Angle of a chord length, in degrees.
%   degrees = distToDeg(dist) converts the distance between two unit
%   vectors to the angle between them.
%
%   Port of dist2deg (include/astrometry/starutil.inc).
degrees = rad2deg(acos(1.0 - dist.^2/2.0));
end

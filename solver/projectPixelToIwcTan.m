function iwc = projectPixelToIwcTan(pixelXY, wcs)
% projectPixelToIwcTan  Convert pixels to intermediate world coordinates.
%
%   iwc = projectPixelToIwcTan(pixelXY, wcs) applies the CD matrix of a
%   TAN WCS to each pixel's offset from CRPIX, giving its position on
%   the tangent plane. The first half of projectPixelToXyzTan; see
%   projectIwcToXyzTan for the second.
%
%   Input Arguments
%     pixelXY - Pixel positions
%       N-by-2 double, [x y] per row
%     wcs - TAN WCS
%       struct with fields crpix (1-by-2) and cd (2-by-2)
%
%   Output Arguments
%     iwc - Intermediate world coordinates
%       N-by-2 double
%       In degrees.
%
%   Algorithm
%     Section 6.1 of PlateSolvingAlgorithm.md, the TAN projection.
%
%   Porting Notes
%     Port of tan_pixelxy2iwc (util/sip.c).
%
%   See also projectIwcToXyzTan, projectPixelToXyzTan.

U = pixelXY(:, 1) - wcs.crpix(1);
V = pixelXY(:, 2) - wcs.crpix(2);
cdMatrix = wcs.cd;
iwc = [cdMatrix(1, 1)*U+cdMatrix(1, 2)*V, cdMatrix(2, 1)*U+cdMatrix(2, 2)*V];
end

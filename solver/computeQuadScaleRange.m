function [minAB, maxAB] = computeQuadScaleRange(indexScaleLower, indexScaleUpper, ...
    pixelScaleLower, pixelScaleUpper, codeTolerance)
% computeQuadScaleRange  Range of quad sizes, in pixels, an index can
%   match.
%
%   [minAB, maxAB] = computeQuadScaleRange(indexScaleLower,
%   indexScaleUpper, pixelScaleLower, pixelScaleUpper, codeTolerance)
%   converts each index's range of quad sizes from arcseconds to pixels,
%   using the field's range of pixel scales. The range is widened by a
%   "scale fudge": how far, in pixels, a C or D star can move before it
%   alone exceeds codeTolerance, for the index's largest quad at the
%   field's smallest pixel scale.
%
%   Input Arguments
%     indexScaleLower, indexScaleUpper - Quad size range of each index
%       scalars or vectors of the same size, one element per index
%       In arcseconds.
%     pixelScaleLower, pixelScaleUpper - Pixel scale range of the field
%       scalars, in arcseconds per pixel
%     codeTolerance - Matching distance for quad codes
%       scalar (solveField's CodeTolerance)
%
%   Output Arguments
%     minAB, maxAB - Quad size range in pixels
%       same size as indexScaleLower
%       The distance between a quad's A and B stars. minAB stays 0 if
%       pixelScaleUpper is 0, and maxAB if pixelScaleLower is 0.
%
%   Algorithm
%     Section 3.5 of PlateSolvingAlgorithm.md, scale and geometric
%     validity constraints.
%
%   Porting Notes
%     Port of solver_compute_quad_range (solver/solver.c), vectorized
%     over the indexes.
%
%   See also checkQuadScale, solverEngine.

% index_scale_upper * 1/sqrt(2) is the side length of the unit square of
% code space, in arcseconds; times codetol, how far a C or D star can
% move before it exceeds the code tolerance. The C code's comment says
% this is then divided by the smallest arcsec-per-pixel scale, but its
% code divides by funits_upper, the largest; this follows the code.
scaleFudge = indexScaleUpper*(1/sqrt(2))*codeTolerance/pixelScaleUpper;

minAB = zeros(size(indexScaleLower));
maxAB = zeros(size(indexScaleUpper));

if pixelScaleUpper ~= 0.0
    minAB = indexScaleLower/pixelScaleUpper - scaleFudge;
end
if pixelScaleLower ~= 0.0
    maxAB = indexScaleUpper/pixelScaleLower + scaleFudge;
end

end

function [quadCenter, quadR2] = computeQuadCenter(fieldXY, quadFieldIds)
% computeQuadCenter  Center and squared radius of a quad's backbone.
%
%   [quadCenter, quadR2] = computeQuadCenter(fieldXY, quadFieldIds) is
%   the midpoint of the quad's A and B stars and the squared distance
%   from it to A.
%
%   Input Arguments
%     fieldXY - Field star positions
%       N-by-2 double, in pixels
%     quadFieldIds - The quad's stars
%       vector of 1-based field star indices, A and B first
%
%   Output Arguments
%     quadCenter - Midpoint of A and B
%       1-by-2 double, in pixels
%     quadR2 - Squared half-length of the backbone
%       double scalar, in pixels squared
%
%   Algorithm
%     Section 5.6 of PlateSolvingAlgorithm.md, matching radius.
%
%   Porting Notes
%     Port of verify_get_quad_center (solver/verify.c). solver_tweak2
%     (solver/solver.c) computes the same thing inline; verifyHit and
%     tweakWcs both call this.
%
%   See also verifyHit, tweakWcs, computeRelevanceRadius2.
starA = fieldXY(quadFieldIds(1), :);
starB = fieldXY(quadFieldIds(2), :);
quadCenter = 0.5*(starA + starB);
quadR2 = sum((starA - quadCenter).^2);
end

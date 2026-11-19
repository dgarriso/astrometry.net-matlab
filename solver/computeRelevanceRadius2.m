function ror2 = computeRelevanceRadius2(quadR2, fieldArea, distractors, nRef, pix2)
% computeRelevanceRadius2  Squared radius of relevance of a match.
%
%   ror2 = computeRelevanceRadius2(quadR2, fieldArea, distractors, nRef,
%   pix2) is the squared radius, around the center of the matching quad,
%   within which stars are scored in verification:
%   quadR2 * max(1, fieldArea*(1 - distractors)/(4*pi*nRef*pix2) - 1).
%   Farther out, the uncertainty of a WCS fitted to one quad makes a
%   star's match too unreliable to count.
%
%   Input Arguments
%     quadR2 - Squared half-length of the quad's backbone
%       scalar, in pixels squared (see computeQuadCenter)
%     fieldArea - Area of the field
%       scalar, in pixels squared
%     distractors - Fraction of field stars expected to have no match
%       scalar in [0, 1]
%     nRef - Number of index stars in the field
%       positive scalar
%     pix2 - Squared positional error
%       scalar, in pixels squared
%
%   Output Arguments
%     ror2 - Squared radius of relevance
%       scalar, in pixels squared
%
%   Algorithm
%     Section 5.6 of PlateSolvingAlgorithm.md, matching radius.
%
%   Porting Notes
%     Port of verify_get_ror2 (solver/verify.c).
%
%   See also verifyHit, refineSipWcs.
ror2 = quadR2*max(1, (fieldArea*(1 - distractors))/(4*pi*nRef*pix2) - 1);
end

function [nMatch, nConflict, nDistractor] = countMatchResults(thetaLocal, bestIndex, thetaDistractor, thetaConflict)
% countMatchResults  Count the matches, conflicts and distractors.
%
%   [nMatch, nConflict, nDistractor] = countMatchResults(thetaLocal,
%   bestIndex, thetaDistractor, thetaConflict) counts, among the field
%   stars scored up to the point of best log-odds, those that matched an
%   index star, those that conflicted with another field star over one,
%   and those with no match. Up to bestIndex, thetaLocal holds only
%   matches and the two sentinel values.
%
%   Input Arguments
%     thetaLocal - Result for each scored field star
%       vector, as scoreStarMatches returns it
%     bestIndex - Position of the best log-odds
%       positive integer scalar, or NaN if nothing was scored
%     thetaDistractor, thetaConflict - The sentinel values
%       scalars (-1 and -2)
%
%   Output Arguments
%     nMatch, nConflict, nDistractor - The counts
%       nonnegative integer scalars; all 0 if bestIndex is NaN
%
%   Algorithm
%     Section 5.7 of PlateSolvingAlgorithm.md, the sequential test.
%
%   Porting Notes
%     Port of verify_count_hits (solver/verify.c).
%
%   See also scoreStarMatches, verifyHit, tweakWcs.
if isnan(bestIndex)
    nMatch = 0;
    nConflict = 0;
    nDistractor = 0;
    return;
end
window = thetaLocal(1:bestIndex);
nDistractor = sum(window == thetaDistractor);
nConflict = sum(window == thetaConflict);
nMatch = bestIndex - nDistractor - nConflict;
end

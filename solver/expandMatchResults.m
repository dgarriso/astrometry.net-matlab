function [fitTheta, fitOdds, excludedFieldIds] = expandMatchResults(matchScore, verifyState, nStars, ...
    finalRefOrder)
% expandMatchResults  Spread the scoring results over every field star.
%
%   [fitTheta, fitOdds, excludedFieldIds] = expandMatchResults(
%   matchScore, verifyState, nStars, finalRefOrder) turns the results of
%   scoreStarMatches, which cover only the field stars scored and refer
%   to index stars by their position in the scored list, into one entry
%   per field star, referring to index stars by their position in the
%   final list.
%
%   Input Arguments
%     matchScore - Scoring results
%       struct from scoreStarMatches (uses thetaLocal, allOdds, iBailed
%       and iStopped)
%     verifyState - The scored star lists
%       struct (uses testGoodIds, the field stars in scoring order)
%     nStars - Number of field stars
%       positive integer scalar
%     finalRefOrder - Index stars in their final order
%       vector of positions in the scored index star list
%
%   Output Arguments
%     fitTheta - Match of each field star
%       nStars-by-1 double
%       The position in finalRefOrder of the index star it matched, or
%       a sentinel: -1 distractor, -2 conflict, -3 not scored, -4 after
%       the bail-out, -5 after the stop.
%     fitOdds - Log-odds contribution of each field star
%       nStars-by-1 double, -Inf for a sentinel
%     excludedFieldIds - Field stars not scored
%       column vector of 1-based indices, ascending
%
%   Algorithm
%     Section 5.10 of PlateSolvingAlgorithm.md, data produced.
%
%   Porting Notes
%     Port of fixup_theta (solver/verify.c), vectorized; the C code
%     loops over the stars.
%
%   See also scoreStarMatches, verifyHit, refineSipWcs.

thetaFiltered = -3;
thetaBailedOut = -4;
thetaStopped = -5;

thetaLocal = matchScore.thetaLocal;
allOdds = matchScore.allOdds;
iBailed = matchScore.iBailed;
iStopped = matchScore.iStopped;
testGoodIds = verifyState.testGoodIds;
nTest = numel(testGoodIds);

% The stars after a bail-out or stop were not scored.
if ~isnan(iBailed)
    thetaLocal(iBailed+1:nTest) = thetaBailedOut;
end
if ~isnan(iStopped)
    thetaLocal(iStopped+1:nTest) = thetaStopped;
end

% inverseRefPerm maps an index star's number to its position in
% finalRefOrder.
inverseRefPerm = zeros(max(finalRefOrder, [], "omitnan"), 1);
inverseRefPerm(finalRefOrder) = 1:numel(finalRefOrder);

fitTheta = zeros(nStars, 1);
fitOdds = zeros(nStars, 1);

% No element depends on another here (unlike scoreStarMatches' loop), so
% the expansion is done with logical indexing.
isSentinel = thetaLocal < 0;
sentinelTest = testGoodIds(isSentinel);
matchedTest = testGoodIds(~isSentinel);
fitTheta(sentinelTest) = thetaLocal(isSentinel);
fitOdds(sentinelTest) = -Inf;
fitTheta(matchedTest) = inverseRefPerm(thetaLocal(~isSentinel));
fitOdds(matchedTest) = allOdds(~isSentinel);

% The complement of testGoodIds, ascending (testGoodIds itself need not
% be sorted: verifyHit's uniformize step reorders it).
isExcluded = true(nStars, 1);
isExcluded(testGoodIds) = false;
excludedFieldIds = find(isExcluded);
fitTheta(excludedFieldIds) = thetaFiltered;
fitOdds(excludedFieldIds) = -Inf;

end

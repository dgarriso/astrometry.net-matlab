function results = queryIndexStarsBatch(indexHandle, fieldCenterXYZs, fieldR2s)
% queryIndexStarsBatch  queryIndexStars for many points at once.
%
%   results = queryIndexStarsBatch(indexHandle, fieldCenterXYZs,
%   fieldR2s) runs K star queries together, with kdtreeRangeSearchBatch.
%   Element k of results is the same as
%   queryIndexStars(indexHandle, fieldCenterXYZs(k,:), fieldR2s(k)).
%   runQuadSearch uses it to fetch the stars of the first round of
%   verification for all the matches of one quad lookup, which often
%   number over 100.
%
%   Input Arguments
%     indexHandle - Handle of the open index
%       positive integer scalar, from openIndexHandle
%     fieldCenterXYZs - Centers of the searches
%       K-by-3 double, one unit vector per row
%     fieldR2s - Squared search radii
%       K-by-1 double, one per query
%
%   Output Arguments
%     results - The stars found
%       K-by-1 struct array, each element as queryIndexStars returns it
%
%   Algorithm
%     Section 5.6 of PlateSolvingAlgorithm.md, matching radius.
%
%   Porting Notes
%     A batched form of startree_search_for (solver/verify.c); the C
%     code queries one match at a time. A wrapper around
%     indexCommand("queryStarsBatch", ...).
%
%   See also queryIndexStars, kdtreeRangeSearchBatch, runQuadSearch.

results = indexCommand("queryStarsBatch", indexHandle, fieldCenterXYZs, fieldR2s);

end

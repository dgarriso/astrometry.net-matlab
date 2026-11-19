function result = queryIndexStars(indexHandle, fieldCenterXYZ, fieldR2)
% queryIndexStars  Find the index stars within a radius of a point.
%
%   result = queryIndexStars(indexHandle, fieldCenterXYZ, fieldR2)
%   returns every star of the index within squared chord distance
%   fieldR2 of the unit vector fieldCenterXYZ, with its ID and sweep
%   number. The stars are in the star tree's traversal order, not
%   sorted; verifyHit sorts them by sweep number.
%
%   Input Arguments
%     indexHandle - Handle of the open index
%       positive integer scalar, from openIndexHandle
%     fieldCenterXYZ - Center of the search
%       1-by-3 double, a unit vector
%     fieldR2 - Squared search radius
%       double scalar
%       A squared chord length on the unit sphere (the match's radius,
%       squared).
%
%   Output Arguments
%     result - The stars found
%       struct with these fields, N rows each (N may be 0):
%       starXYZ  N-by-3 unit vectors.
%       starID   N-by-1 star IDs (0-based rows of the star tree).
%       sweep    N-by-1 sweep numbers: each star's brightness rank
%                within its healpix.
%
%   Algorithm
%     Section 5.6 of PlateSolvingAlgorithm.md, matching radius.
%
%   Porting Notes
%     Takes the place of startree_search_for and startree_get_sweep as
%     verification calls them (solver/verify.c). A wrapper around
%     indexCommand("queryStars", ...).
%
%   See also queryIndexStarsBatch, verifyHit, indexCommand.

result = indexCommand("queryStars", indexHandle, fieldCenterXYZ, fieldR2);

end

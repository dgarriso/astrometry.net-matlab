function [excludedIds, cache] = computeFieldDedupExclusions(cache, field, fieldXY, radii)
% computeFieldDedupExclusions  Field stars that duplicate a brighter one.
%
%   [excludedIds, cache] = computeFieldDedupExclusions(cache, field,
%   fieldXY, radii) returns the field stars that verification of one
%   match drops as duplicates: a star within radii(i) of a brighter
%   kept star i. Verification runs this for every match tested, with
%   radii that differ from match to match, so the expensive part is
%   cached:
%     - Once per cache growth, a range search at the largest radius
%       asked for so far finds every pair of stars that close, a short
%       list (a few hundred pairs, against thousands of stars).
%     - Each call then walks only those pairs, in order, with that
%       call's radii. A smaller radius can only drop fewer stars, so the
%       pairs found at the largest radius include every pair that
%       matters.
%   The caller owns the cache and passes it in and out.
%
%   Input Arguments
%     cache - Pairs found so far
%       struct with fields maxRadius, pairI, pairJ, pairD, uniqueStars
%       and idxMap; a new cache has maxRadius [] and zeros(0,1) in the
%       others
%     field - The field
%       struct from preprocessField (uses kdtree and doDedup)
%     fieldXY - Field star positions
%       N-by-2 double, in pixels, brightest first
%     radii - Duplicate radius of each star
%       N-by-1 double, in pixels
%
%   Output Arguments
%     excludedIds - Stars dropped as duplicates
%       column vector of 1-based field star indices, ascending
%       Empty if field.doDedup is false. The quad's own stars are
%       excluded separately, by verifyHit.
%     cache - The cache, grown if radii went past maxRadius
%       struct
%
%   Algorithm
%     Section 3.7 of PlateSolvingAlgorithm.md, deduplication.
%
%   Porting Notes
%     Port of verify_deduplicate_field_stars (solver/verify.c). The C
%     code does a range search for every match; caching the pairs gives
%     the same result much faster.
%
%   See also verifyHit, preprocessField.

nStars = size(fieldXY, 1);

if ~field.doDedup
    excludedIds = zeros(0, 1);
    return;
end

largestRadius = max(radii);

if isempty(cache.maxRadius) || largestRadius > cache.maxRadius
    % Redo the range search at the new largest radius, the widest needed
    % so far (see the help above).
    [neighborCells, distCells] = rangesearch(field.kdtree, fieldXY, largestRadius);
    cache.maxRadius = largestRadius;

    % Keep just the (i,j,dist) pairs with i < j and dist <= largestRadius,
    % usually far fewer than the stars (214 pairs for 3067 stars, for
    % example). This makes every later call cheap.
    pairFirstCells = cell(nStars, 1);
    pairSecondCells = cell(nStars, 1);
    pairDistCells = cell(nStars, 1);
    for i = 1:nStars
        neighbours = neighborCells{i};
        neighborDists = distCells{i};
        keep = neighbours > i; % each pair once, the fainter star second
        % rangesearch returns rows; make columns so cat(1, ...) below
        % stacks them.
        pairFirstCells{i} = repmat(i, sum(keep), 1);
        pairSecondCells{i} = neighbours(keep).';
        pairDistCells{i} = neighborDists(keep).';
    end
    cache.pairI = cat(1, pairFirstCells{:});
    cache.pairJ = cat(1, pairSecondCells{:});
    cache.pairD = cat(1, pairDistCells{:});
    % pairI is ascending (built in order of i), the order the trim below
    % needs.
    cache.uniqueStars = unique([cache.pairI; cache.pairJ]);
    cache.idxMap = zeros(nStars, 1);
    cache.idxMap(cache.uniqueStars) = 1:numel(cache.uniqueStars);
end

% Trim for this call, over the pair list only: pair (i,j) counts if
% dist(i,j) <= radii(i), the C code's test. A field with no close pairs
% returns at once.
if isempty(cache.pairI)
    excludedIds = zeros(0, 1);
    return;
end

active = cache.pairD <= radii(cache.pairI);
if ~any(active)
    excludedIds = zeros(0, 1);
    return;
end

activeFirst = cache.idxMap(cache.pairI(active));
activeSecond = cache.idxMap(cache.pairJ(active));

% The same walk, over the stars of the active pairs only.
nUnique = numel(cache.uniqueStars);
localKeepers = true(nUnique, 1);
for k = 1:numel(activeFirst)
    if localKeepers(activeFirst(k))
        localKeepers(activeSecond(k)) = false;
    end
end

excludedIds = sort(cache.uniqueStars(~localKeepers));

end

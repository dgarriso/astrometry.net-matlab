function [pointIds, pointDist2, pointQuery] = kdtreeRangeSearchBatch(tree, queries, maxDist2)
% kdtreeRangeSearchBatch  kdtreeRangeSearch for many points at once.
%
%   [pointIds, pointDist2, pointQuery] = kdtreeRangeSearchBatch(tree,
%   queries, maxDist2) returns the same points, in the same order, as
%   calling kdtreeRangeSearch once per query.
%
%   All the queries walk the tree together, one level per round, so
%   MATLAB's per-statement cost is paid once per level instead of once
%   per (query, node) visit. It is faster than one query at a time from
%   about 100 queries up (about 7 us per query at 300 or more, against
%   18 us), and slower below.
%
%   To keep the single search's order, each (query, node) pair carries a
%   path key (far child 2k, near child 2k+1). The index trees are
%   complete, so every leaf key has the same length, and sorting the
%   hits by (query, key, row) gives the single search's order.
%
%   Input Arguments
%     tree - The k-d tree
%       struct, as kdtreeRangeSearch takes it
%     queries - Query points
%       M-by-D double, one per row
%     maxDist2 - Squared search radius
%       scalar for every query, or M-by-1 vector, one per query
%
%   Output Arguments
%     pointIds - The points found, for all queries
%       column vector of 0-based rows of tree.data
%     pointDist2 - Their squared distances
%       column vector
%     pointQuery - The query each point was found for
%       column vector of 1-based rows of queries
%     Sorted by query, and within a query in kdtreeRangeSearch's order.
%
%   Algorithm
%     Sections 4.4 and 4.5 of PlateSolvingAlgorithm.md: the k-d tree
%     and range search.
%
%   Porting Notes
%     A batched form of kdtree_rangesearch_options
%     (libkd/kdtree_internal.c); the C code has no batched search. It
%     has kdtreeRangeSearch's known divergence for queries outside the
%     tree's range.
%
%   See also kdtreeRangeSearch, queryIndexStarsBatch.

data = tree.data;
splitVal = tree.splitVal;
splitDim = tree.splitDim;
lr = tree.lr;
nInterior = tree.nInterior;
if ~isnumeric(data) && data.IsLoaded
    data = data.Values; % already in memory: index it directly
end
nQueries = size(queries, 1);
perQuery = ~isscalar(maxDist2);
maxDist = sqrt(maxDist2);
activeNode = zeros(nQueries, 1);
activeQuery = (1:nQueries)';
pathKey = zeros(nQueries, 1);
idChunks = {};
distChunks = {};
queryChunks = {};
keyChunks = {};
% All queries walk the tree together, one level per round. activeNode,
% activeQuery and pathKey list the (node, query) pairs of the round,
% with each pair's path key (see the help).
while ~isempty(activeNode)
    isLeaf = activeNode >= nInterior;
    if any(isLeaf)
        % Leaves: test the points of every (leaf, query) pair at once,
        % and keep the hits with their query and path key.
        leafId = activeNode(isLeaf) - nInterior;
        leafQuery = activeQuery(isLeaf);
        leafKey = pathKey(isLeaf);
        leafFirst = zeros(size(leafId));
        hasPrev = leafId ~= 0;
        leafFirst(hasPrev) = lr(leafId(hasPrev)) + 1;
        leafLast = lr(leafId+1);
        leafCounts = leafLast - leafFirst + 1;
        keep = leafCounts > 0;
        leafQuery = leafQuery(keep);
        leafKey = leafKey(keep);
        leafFirst = leafFirst(keep);
        leafCounts = leafCounts(keep);
        if ~isempty(leafCounts)
            % reshape: repelem of a scalar returns a row, keep columns
            pairIds = reshape(repelem((1:numel(leafCounts))', leafCounts), [], 1);
            offsets = (0:sum(leafCounts)-1)' - reshape(repelem(cumsum(leafCounts) - leafCounts, leafCounts), [], 1);
            pointRow = leafFirst(pairIds) + offsets + 1; % 1-based row into DATA
            pairQuery = leafQuery(pairIds);
            if isnumeric(data)
                leafData = data(pointRow, :);
            else
                leafData = data.rows(pointRow); % LazyIndexArray: same values, read on demand
            end
            diffs = leafData - queries(pairQuery, :);
            dist2 = sum(diffs.^2, 2);
            if perQuery
                hit = dist2 <= maxDist2(pairQuery);
            else
                hit = dist2 <= maxDist2;
            end
            idChunks{end+1} = pointRow(hit) - 1; %#ok<AGROW>
            distChunks{end+1} = dist2(hit); %#ok<AGROW>
            queryChunks{end+1} = pairQuery(hit); %#ok<AGROW>
            keyChunks{end+1} = leafKey(pairIds(hit)); %#ok<AGROW>
        end
        activeNode = activeNode(~isLeaf);
        activeQuery = activeQuery(~isLeaf);
        pathKey = pathKey(~isLeaf);
        if isempty(activeNode)
            break;
        end
    end
    % Interior nodes: the single search's own descent test, per pair.
    splitValue = splitVal(activeNode+1);
    % reshape: with a single query, QUERIES is a row and linear indexing
    % into it would return a row
    queryValue = reshape(queries(activeQuery+(splitDim(activeNode+1)-1)*nQueries), [], 1);
    goLeft = queryValue < splitValue; % near child is the left one
    % C's split - query (near child left) or query - split: in IEEE
    % arithmetic a - b is exactly -(b - a), so abs gives the same values.
    gap = abs(queryValue - splitValue);
    if perQuery
        visitBoth = gap <= maxDist(activeQuery);
    else
        visitBoth = gap <= maxDist;
    end
    nearNode = 2*activeNode + 1 + ~goLeft;  % left = 2n+1, right = 2n+2
    farNode = 2*activeNode + 2 - ~goLeft;
    activeNode = [nearNode; farNode(visitBoth)];
    activeQuery = [activeQuery; activeQuery(visitBoth)]; %#ok<AGROW> next level's frontier, replaced each pass
    pathKey = [2*pathKey+1; 2*pathKey(visitBoth)];
end
% Sort the hits by query, path key and row: the single search's order.
pointIds = vertcat(zeros(0, 1), idChunks{:});
pointDist2 = vertcat(zeros(0, 1), distChunks{:});
pointQuery = vertcat(zeros(0, 1), queryChunks{:});
pointKey = vertcat(zeros(0, 1), keyChunks{:});
[~, order] = sortrows([pointQuery, pointKey, pointIds]);
pointIds = pointIds(order);
pointDist2 = pointDist2(order);
pointQuery = pointQuery(order);
end

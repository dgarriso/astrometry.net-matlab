function [pointIds, pointDist2] = kdtreeRangeSearch(tree, query, maxDist2)
% kdtreeRangeSearch  Find the points of an index k-d tree near a point.
%
%   [pointIds, pointDist2] = kdtreeRangeSearch(tree, query, maxDist2)
%   returns every point of the tree within squared distance maxDist2 of
%   query, in astrometry.net's traversal order: depth first, pushing
%   the near child and then the far child (if it is within reach), so
%   the far child is visited first; rows ascend within a leaf. The order
%   matters, since it decides which quad the search accepts first.
%   kdtreeRangeSearchBatch does the same for many queries at once, and
%   is faster from about 100 queries up.
%
%   Input Arguments
%     tree - The k-d tree
%       struct with these fields (see indexCommand and parseIndexFits):
%       data       Npoints-by-D points, a matrix or a LazyIndexArray.
%       splitVal   Split value of each interior node.
%       splitDim   Split dimension (1-based) of each interior node.
%       lr         Last point (0-based) of each leaf.
%       nInterior  Number of interior nodes.
%     query - The query point
%       1-by-D double
%     maxDist2 - Squared search radius
%       double scalar
%
%   Output Arguments
%     pointIds - The points found
%       column vector of 0-based rows of tree.data
%     pointDist2 - Their squared distances
%       column vector
%
%   Algorithm
%     Sections 4.4 and 4.5 of PlateSolvingAlgorithm.md: the k-d tree
%     and range search.
%
%   Porting Notes
%     Port of kdtree_rangesearch_options (libkd/kdtree_internal.c) for
%     the trees of the index files: complete trees with split values
%     and no bounding boxes.
%
%     Known divergence: when a query has a coordinate outside the tree's
%     range (minval to maxval; (1-sqrt(2))/2 to (1+sqrt(2))/2 for the
%     code trees), the C code cannot convert it to the tree's integer
%     type and takes a fallback descent that stores each split in the
%     integer data type ("dtype rsplit = POINT_TE(...)"), truncating it
%     to 0 or 1, so it can miss points within maxDist2. This search finds
%     them. Solutions have been the same, but the quads-matched and
%     scale-ok counters can be higher than solve-field's, and an extra
%     hit can be fitted and verified
%     (AN_Investigations/qmatched_2026-10-23).
%
%   See also kdtreeRangeSearchBatch, indexCommand, decodeKdSplits.

data = tree.data;
splitVal = tree.splitVal;
splitDim = tree.splitDim;
lr = tree.lr;
nInterior = tree.nInterior;
if ~isnumeric(data) && data.IsLoaded
    data = data.Values; % already in memory: index it directly (no per-leaf method call)
end
maxDist = sqrt(maxDist2);
nodeStack = zeros(1, 400); % the C code's nodestack[100], with margin
stackSize = 1;
nodeStack(1) = 0;
capacity = 64;
pointIds = zeros(capacity, 1);
pointDist2 = zeros(capacity, 1);
nFound = 0;

% Depth-first walk with an explicit stack. Nodes are numbered from 0 as
% in a heap (the children of n are 2n+1 and 2n+2); nodes nInterior and
% up are the leaves.
while stackSize >= 1
    nodeId = nodeStack(stackSize);
    stackSize = stackSize - 1;
    if nodeId >= nInterior
        % A leaf: test its points, 0-based rows lr(leafId)+1 to
        % lr(leafId+1) (from 0 for the first leaf).
        leafId = nodeId - nInterior;
        if leafId == 0
            leafFirst = 0;
        else
            leafFirst = lr(leafId) + 1;
        end
        leafLast = lr(leafId+1);
        leafRows = (leafFirst:leafLast) + 1;
        if isnumeric(data)
            leafData = data(leafRows, :);
        else
            leafData = data.rows(leafRows); % LazyIndexArray: read on demand
        end
        diffs = leafData - query;
        dist2 = sum(diffs.^2, 2);
        keep = find(dist2 <= maxDist2);
        nKeep = numel(keep);
        if nKeep > 0
            if nFound + nKeep > capacity
                capacity = max(capacity*2, nFound + nKeep);
                pointIds(capacity) = 0;  % grows, zero-filling the new tail
                pointDist2(capacity) = 0;
            end
            pointIds(nFound+1:nFound+nKeep) = leafRows(keep)' - 1;
            pointDist2(nFound+1:nFound+nKeep) = dist2(keep);
            nFound = nFound + nKeep;
        end
    else
        % An interior node: push the near child, then the far child if the
        % query is within maxDist of the split, so the far child is
        % visited first.
        splitValue = splitVal(nodeId+1);
        queryValue = query(splitDim(nodeId+1));
        left = 2*nodeId + 1;
        right = 2*nodeId + 2;
        if queryValue < splitValue
            stackSize = stackSize + 1;
            nodeStack(stackSize) = left;
            if (splitValue - queryValue) <= maxDist
                stackSize = stackSize + 1;
                nodeStack(stackSize) = right;
            end
        else
            stackSize = stackSize + 1;
            nodeStack(stackSize) = right;
            if (queryValue - splitValue) <= maxDist
                stackSize = stackSize + 1;
                nodeStack(stackSize) = left;
            end
        end
    end
end

pointIds = pointIds(1:nFound);
pointDist2 = pointDist2(1:nFound);
end

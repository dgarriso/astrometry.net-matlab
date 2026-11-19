function order = astrometrySortOrder(sortKeys, direction)
% astrometrySortOrder  Sort order as astrometry.net 0.97 produces it.
%
%   order = astrometrySortOrder(sortKeys, direction) returns the column
%   vector order such that sortKeys(order) is sorted in direction,
%   with tied keys in the same order as astrometry.net 0.97's
%   permuted_sort puts them. NaN keys compare equal to each other and
%   sort last in both directions, as in the C comparators.
%
%   extractStars, findPeaksInObject and verifyHit use it when the
%   MatchAstrometrySort option is true (the default), so that stars
%   and peaks of equal brightness, and catalog stars of equal sweep
%   number, come out in solve-field's order.
%
%   Input Arguments
%     sortKeys - The values to sort
%       numeric vector
%     direction - Sort direction
%       "ascend" | "descend"
%
%   Output Arguments
%     order - The sort order
%       column vector of indices into sortKeys
%
%   Porting Notes
%     Ports permuted_sort (util/permutedsort.c) of astrometry.net 0.97
%     with an identity starting permutation and the
%     compare_{doubles,floats,ints}_{asc,desc} comparators, and the
%     sort it calls: the FreeBSD QSORT_R that 0.97 always uses
%     (util/qsort_reentrant.c, Bentley and McIlroy's quicksort). That
%     sort is not stable, so tied keys can come out in a different
%     order than MATLAB's stable sort (and glibc's qsort_r, which 0.78
%     used) gives. QSORT_R is ported step for step:
%       - fewer than 7 elements: insertion sort
%       - pivot: the middle element; the median of three (first,
%         middle, last) above 7 elements; the median of three medians
%         above 40
%       - a three-way partition that swaps keys equal to the pivot out
%         to both ends, then swaps them back into the middle
%       - an insertion sort of the whole range if the partition made
%         no swap
%     The left part is sorted before the right, as in the C (which
%     recurses left and loops right); the parts are disjoint, so the
%     order in which they are processed does not affect the result.
%
%     With no tied keys (and no NaN), every correct sort gives the same
%     order, so MATLAB's sort is used directly.
%
%     The comparators only ever compare keys, so the keys are replaced
%     by integer ranks first (equal keys, and all NaNs, share a rank)
%     and the quicksort compares ranks.
%
%   See also sort, extractStars, findPeaksInObject, verifyHit.

sortKeys = sortKeys(:);
n = numel(sortKeys);
isNanKey = isnan(sortKeys);
[uniqueKeys, ~, keyRank] = unique(sortKeys(~isNanKey));
nUnique = numel(uniqueKeys);
if nUnique == n
    [~, order] = sort(sortKeys, direction);
    return;
end

if direction == "descend"
    keyRank = nUnique + 1 - keyRank;
end
ranks = zeros(n, 1);
ranks(~isNanKey) = keyRank;
ranks(isNanKey) = nUnique + 1;
permutation = (1:n)';

% Ranges still to sort, as [first index, element count].
pending = zeros(0, 2);
rangeStart = 1;
rangeSize = n;
while true
    if rangeSize < 7
        [ranks, permutation] = insertionSort(ranks, permutation, rangeStart, rangeSize);
        [rangeStart, rangeSize, pending, done] = nextRange(pending);
        if done
            break;
        end
        continue;
    end

    % Pivot: the middle element, or a median of samples (QSORT_R's pl, pm,
    % pn, d).
    iMid = rangeStart + floor(rangeSize/2);
    if rangeSize > 7
        iLow = rangeStart;
        iHigh = rangeStart + rangeSize - 1;
        if rangeSize > 40
            spacing = floor(rangeSize/8);
            iLow = med3(ranks, iLow, iLow+spacing, iLow+2*spacing);
            iMid = med3(ranks, iMid-spacing, iMid, iMid+spacing);
            iHigh = med3(ranks, iHigh-2*spacing, iHigh-spacing, iHigh);
        end
        iMid = med3(ranks, iLow, iMid, iHigh);
    end
    [ranks, permutation] = swapOne(ranks, permutation, rangeStart, iMid);
    pivotRank = ranks(rangeStart);

    % Three-way partition. leftScan and rightScan (QSORT_R's pb and pc)
    % scan inward; keys equal to the pivot are swapped out to leftEqual and
    % rightEqual (pa and pd), the next free slots at each end.
    leftEqual = rangeStart + 1;
    leftScan = leftEqual;
    rightScan = rangeStart + rangeSize - 1;
    rightEqual = rightScan;
    swapped = false;
    while true
        while leftScan <= rightScan && ranks(leftScan) <= pivotRank
            if ranks(leftScan) == pivotRank
                swapped = true;
                [ranks, permutation] = swapOne(ranks, permutation, leftEqual, leftScan);
                leftEqual = leftEqual + 1;
            end
            leftScan = leftScan + 1;
        end
        while leftScan <= rightScan && ranks(rightScan) >= pivotRank
            if ranks(rightScan) == pivotRank
                swapped = true;
                [ranks, permutation] = swapOne(ranks, permutation, rightScan, rightEqual);
                rightEqual = rightEqual - 1;
            end
            rightScan = rightScan - 1;
        end
        if leftScan > rightScan
            break;
        end
        [ranks, permutation] = swapOne(ranks, permutation, leftScan, rightScan);
        swapped = true;
        leftScan = leftScan + 1;
        rightScan = rightScan - 1;
    end

    if ~swapped
        % QSORT_R's "switch to insertion sort" over the whole range.
        [ranks, permutation] = insertionSort(ranks, permutation, rangeStart, rangeSize);
        [rangeStart, rangeSize, pending, done] = nextRange(pending);
        if done
            break;
        end
        continue;
    end

    % Swap the keys equal to the pivot back into the middle.
    rangeEnd = rangeStart + rangeSize; % one past the end
    nSwap = min(leftEqual - rangeStart, leftScan - leftEqual);
    [ranks, permutation] = swapBlocks(ranks, permutation, rangeStart, leftScan-nSwap, nSwap);
    nSwap = min(rightEqual - rightScan, rangeEnd - rightEqual - 1);
    [ranks, permutation] = swapBlocks(ranks, permutation, leftScan, rangeEnd-nSwap, nSwap);

    leftCount = leftScan - leftEqual;
    rightCount = rightEqual - rightScan;
    if leftCount > 1
        pending(end+1, :) = [rangeStart, leftCount]; %#ok<AGROW>
    end
    if rightCount > 1
        rangeStart = rangeEnd - rightCount;
        rangeSize = rightCount;
    else
        [rangeStart, rangeSize, pending, done] = nextRange(pending);
        if done
            break;
        end
    end
end
order = permutation;
end

function [rangeStart, rangeSize, pending, done] = nextRange(pending)
% nextRange  Pop the next range off the pending stack.
%   [rangeStart, rangeSize, pending, done] = nextRange(pending) pops
%   the last [rangeStart, rangeSize] row of pending; done is true (and
%   the range 0, 0) when pending is empty.
done = isempty(pending);
if done
    rangeStart = 0;
    rangeSize = 0;
    return;
end
rangeStart = pending(end, 1);
rangeSize = pending(end, 2);
pending(end, :) = [];
end

function iMedian = med3(ranks, i, j, k)
% med3  The index of the median of three elements.
%   iMedian = med3(ranks, i, j, k) is whichever of i, j, k indexes the
%   median of ranks(i), ranks(j), ranks(k).
%
%   Port of QSORT_R's med3, including which index it returns for ties.
if ranks(i) < ranks(j)
    if ranks(j) < ranks(k)
        iMedian = j;
    elseif ranks(i) < ranks(k)
        iMedian = k;
    else
        iMedian = i;
    end
else
    if ranks(j) > ranks(k)
        iMedian = j;
    elseif ranks(i) < ranks(k)
        iMedian = i;
    else
        iMedian = k;
    end
end
end

function [ranks, permutation] = insertionSort(ranks, permutation, rangeStart, rangeSize)
% insertionSort  Insertion-sort one range.
%   [ranks, permutation] = insertionSort(ranks, permutation, rangeStart,
%   rangeSize) sorts the rangeSize elements of ranks starting at
%   rangeStart, moving the permutation with them.
%
%   Port of QSORT_R's insertion sort.
for k = rangeStart+1:rangeStart+rangeSize-1
    j = k;
    while j > rangeStart && ranks(j-1) > ranks(j)
        [ranks, permutation] = swapOne(ranks, permutation, j, j-1);
        j = j - 1;
    end
end
end

function [ranks, permutation] = swapOne(ranks, permutation, i, j)
% swapOne  Swap two elements.
%   [ranks, permutation] = swapOne(ranks, permutation, i, j) swaps
%   elements i and j of ranks and of permutation.
t = ranks(i);
ranks(i) = ranks(j);
ranks(j) = t;
t = permutation(i);
permutation(i) = permutation(j);
permutation(j) = t;
end

function [ranks, permutation] = swapBlocks(ranks, permutation, i, j, blockSize)
% swapBlocks  Swap two blocks of elements.
%   [ranks, permutation] = swapBlocks(ranks, permutation, i, j,
%   blockSize) swaps the blockSize-element blocks starting at i and j
%   of ranks and of permutation (blocks that never overlap where
%   QSORT_R uses it).
%
%   Port of QSORT_R's vecswap.
if blockSize > 0
    ii = i:i+blockSize-1;
    jj = j:j+blockSize-1;
    t = ranks(ii);
    ranks(ii) = ranks(jj);
    ranks(jj) = t;
    t = permutation(ii);
    permutation(ii) = permutation(jj);
    permutation(jj) = t;
end
end

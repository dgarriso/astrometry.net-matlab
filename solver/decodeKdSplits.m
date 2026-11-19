function [splitVal, splitDim] = decodeKdSplits(splitRaw, dimMask, scale, minValue)
% decodeKdSplits  Unpack the split nodes of an index k-d tree.
%
%   [splitVal, splitDim] = decodeKdSplits(splitRaw, dimMask, scale,
%   minValue) unpacks every interior node of a k-d tree at once. Each
%   stored integer holds the split dimension in its low bits and the
%   split value in the rest: dim = mod(raw, dimMask+1), and the value
%   is (raw - dim)/scale + minValue(dim+1).
%
%   Input Arguments
%     splitRaw - Stored split values
%       nInterior-by-1 double
%     dimMask - Mask of the dimension bits
%       nonnegative integer scalar (see parseIndexFits)
%     scale, minValue - Conversion of the tree's stored integers
%       scalar and 1-by-D vector, from the tree's range extension
%
%   Output Arguments
%     splitVal - Split value of each interior node
%       nInterior-by-1 double
%     splitDim - Split dimension of each interior node, 1-based
%       nInterior-by-1 double
%
%   Algorithm
%     Section 4.4 of PlateSolvingAlgorithm.md, the k-d tree.
%
%   Porting Notes
%     The per-node unpacking of libkd/kdtree_internal.c, done for all
%     nodes when the index is opened.
%
%   See also parseIndexFits, kdtreeRangeSearch.

splitRaw = splitRaw(:);
dim = mod(splitRaw, dimMask + 1);
splitDim = dim + 1;
splitVal = (splitRaw - dim)/scale + reshape(minValue(splitDim), [], 1);

end

function [paddedBins, binCounts, binOfStar, cache] = computeFieldUniformizeBins(cache, fieldXY, fieldW, fieldH, ...
    nBinsWide, nBinsHigh)
% computeFieldUniformizeBins  Group the field stars by grid bin.
%
%   [paddedBins, binCounts, binOfStar, cache] =
%   computeFieldUniformizeBins(cache, fieldXY, fieldW, fieldH,
%   nBinsWide, nBinsHigh) groups the field stars by the bin of an
%   nBinsWide-by-nBinsHigh grid they fall in, keeping their order
%   (brightest first) within each bin. Verification uniformizes the
%   field stars for every match it tests, and the grouping depends only
%   on the stars' positions and the grid size, which takes only a few
%   values in a search. So each grouping is computed once and cached;
%   verifyHit then removes the few stars a match excludes. The caller
%   owns the cache and passes it in and out.
%
%   Input Arguments
%     cache - Groupings computed so far
%       cell array of structs with fields uniNw, uniNh, paddedBins,
%       binLens and binOfStar, one per grid size; {} at first
%     fieldXY - Field star positions
%       N-by-2 double, in pixels, brightest first
%     fieldW, fieldH - Field size
%       scalars, in pixels
%     nBinsWide, nBinsHigh - Grid size
%       positive integer scalars
%
%   Output Arguments
%     paddedBins - The stars of each bin
%       max(binCounts)-by-(nBinsWide*nBinsHigh) double
%       Column b holds the 1-based field star indices of 0-based bin
%       b-1, in order, in rows 1:binCounts(b); the rest is 0.
%     binCounts - Stars in each bin
%       (nBinsWide*nBinsHigh)-by-1 double
%     binOfStar - Bin of each field star
%       N-by-1 double, 0-based (see computeXyBinIds)
%     cache - The cache, with this grid size added if it was new
%       cell array
%
%   Algorithm
%     Section 5.3 of PlateSolvingAlgorithm.md, uniformize.
%
%   Porting Notes
%     The grouping step of verify_uniformize_field (solver/verify.c),
%     which the C code redoes for every match. A numeric matrix, not a
%     cell array, so verifyHit's round-robin walk stays fast.
%
%   See also verifyHit, computeXyBinIds.

for k = 1:numel(cache)
    if cache{k}.uniNw == nBinsWide && cache{k}.uniNh == nBinsHigh
        paddedBins = cache{k}.paddedBins;
        binCounts = cache{k}.binLens;
        binOfStar = cache{k}.binOfStar;
        return;
    end
end

nStars = size(fieldXY, 1);
nBins = nBinsWide*nBinsHigh;
binOfStar = computeXyBinIds(fieldXY, fieldW, fieldH, nBinsWide, nBinsHigh); % 0-based, one per star
binCounts = accumarray(binOfStar + 1, 1, [nBins 1]);
% A stable sort by bin keeps the stars in index order within each bin.
[sortedBin, starOrder] = sort(binOfStar + 1);
% Row k of bin b's column is the bin's k-th star.
binStart = cumsum([0; binCounts(1:end-1)]);
rowInBin = (1:nStars)' - binStart(sortedBin);
paddedBins = zeros(max([binCounts; 0]), nBins);
paddedBins(sub2ind(size(paddedBins), rowInBin, sortedBin)) = starOrder;

newEntry.uniNw = nBinsWide;
newEntry.uniNh = nBinsHigh;
newEntry.paddedBins = paddedBins;
newEntry.binLens = binCounts;
newEntry.binOfStar = binOfStar;
cache{end+1} = newEntry;

end

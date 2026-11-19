function [nPeaks, peakX, peakY] = findPeaksInObject(inputImage, noiseSigma, minSeparation, saddleSigmas, ...
    maxPeaks, minPeak, matchAstrometrySort)
% findPeaksInObject  Find the separate peaks of one object.
%
%   [nPeaks, peakX, peakY] = findPeaksInObject(inputImage, noiseSigma,
%   minSeparation, saddleSigmas, maxPeaks, minPeak, matchAstrometrySort)
%   finds the peaks of a smoothed object cutout and drops those that are
%   part of a brighter peak:
%     1. A candidate is an interior pixel at least minPeak with no
%        neighbor brighter (so every pixel of a flat top is one).
%     2. Sort the candidates brightest first, keeping the first
%        maxPeaks.
%     3. Drop a peak joined to a brighter one by a high saddle: one in the
%        same connected region above its level (the peak value minus
%        saddleSigmas noise levels, at least the noise level and at most
%        0.99 times the peak). The brightest peak is never tested.
%     4. Drop a peak closer than minSeparation to a brighter one.
%
%   Input Arguments
%     inputImage - The smoothed object cutout
%       numeric matrix
%     noiseSigma - Noise level
%       scalar, in image units
%     minSeparation - Smallest distance between two peaks
%       scalar, in pixels
%     saddleSigmas - Saddle depth that separates two peaks
%       scalar, in noise levels
%     maxPeaks - Most peaks to keep in this object
%       positive integer scalar (dallpeaks' maxper)
%     minPeak - Smallest peak value
%       scalar, in image units
%     matchAstrometrySort - Tie order of the brightness sort
%       logical scalar: true for astrometrySortOrder (astrometry.net
%       0.97's order), false for MATLAB's stable sort (glibc's order)
%
%   Output Arguments
%     nPeaks - Number of peaks
%       nonnegative integer scalar
%     peakX, peakY - Peak positions
%       1-by-nPeaks double, 1-based pixels of the cutout, brightest
%       first
%
%   Algorithm
%     Section 2.6 of PlateSolvingAlgorithm.md, deblending: the saddle
%     test, the minimum-separation test, and why the brightest peak is
%     never tested.
%
%   Porting Notes
%     Port of dpeaks (util/dpeaks.c), with smoothimage 0 and checkpeaks
%     1, the values its only caller, dallpeaks, passes. The C code labels
%     the image once per candidate (dfind2); here the candidates are
%     found with whole-array comparisons, and each distinct level is
%     labeled once with bwlabel. Checked against the compiled dpeaks on
%     5,501 test images (flat tops, diagonal ties, star fields): the same
%     peaks in the same order.
%
%   See also findObjectPeaks, astrometrySortOrder.

nx = size(inputImage, 2);
ny = size(inputImage, 1);

% 1. The candidates. dpeaks' rule: an interior pixel >= minpeak is a peak
% if no neighbour is strictly greater, so equal neighbours (flat tops)
% are all candidates, and the joined-peak test below keeps the first in
% sort order. (Taking the 3x3 box's maximum instead keeps only one pixel
% of a tie, and the wrong one of a "/" diagonal pair.) A NaN center is
% left out; in the C code it would fail the pk >= minpeak assertion.
innerRows = 2:ny-1;
innerCols = 2:nx-1;
centerValues = inputImage(innerRows, innerCols);
isPeak = ~(centerValues < minPeak) & ~isnan(centerValues);
for dx = -1:1
    for dy = -1:1
        if (dx == 0) && (dy == 0)
            continue
        end
        isPeak = isPeak & ~(inputImage(innerRows+dy, innerCols+dx) > centerValues);
    end
end
% Row-major candidate order, as dpeaks.c's "for (j...) for (i...)" scan
[candidateX, candidateY] = find(isPeak.');
candidateX = reshape(candidateX, 1, []) + 1;  % row vectors whatever isPeak's shape
candidateY = reshape(candidateY, 1, []) + 1;
nPeaks = min(numel(candidateX), maxPeaks);

% 2. Sort the candidates brightest first, as dpeaks sorts its peaks
% (permuted_sort with compare_floats_desc), and keep the first maxPeaks.
candidateValue = inputImage(sub2ind(size(inputImage), candidateY, candidateX));
if matchAstrometrySort
    peakOrder = astrometrySortOrder(candidateValue, "descend")';
else
    [~, peakOrder] = sort(candidateValue, "descend");
end
peakOrder(nPeaks+1:end) = [];

% The peaks' positions, in sorted order
peakX = candidateX(peakOrder);
peakY = candidateY(peakOrder);
peakIndex = sub2ind(size(inputImage), peakY, peakX);

% Drop joined peaks and close peaks. Each peak's tests depend only on its
% own level and on where the brighter peaks are (not on whether they were
% kept), so peaks sharing a level can share one labelling.
keep = true(nPeaks, 1);

% 3. Peaks joined by a high saddle: peak i is dropped if its pixel is not
% above its level, or if it lies in the same connected region (image >
% level) as any brighter peak. As in dpeaks, the brightest peak is never
% tested (its j loop is empty).
peakValues = inputImage(peakIndex);
level = peakValues - (saddleSigmas*noiseSigma);
level = max(level, noiseSigma);
level = min(level, 0.99*peakValues);
[levels, ~, levelId] = unique(level);
connectivity = 8;
for k = 1:numel(levels)
    members = find(levelId == k);
    members = members(members > 1);
    if isempty(members)
        continue
    end
    labelImage = bwlabel(inputImage > levels(k), connectivity);
    peakLabel = labelImage(peakIndex);
    for i = members.'
        if (peakLabel(i) == 0) || any(peakLabel(1:i-1) == peakLabel(i))
            keep(i) = 0;
        end
    end
end

% 4. Peaks closer than minSeparation to a brighter one
for i = 2:nPeaks
    dx = peakX(1:i-1) - peakX(i);
    dy = peakY(1:i-1) - peakY(i);
    if any((dx.^2 + dy.^2) < minSeparation^2)
        keep(i) = 0;
    end
end

nPeaks = sum(keep);
peakX = peakX(keep);
peakY = peakY(keep);

end

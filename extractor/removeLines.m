function keep = removeLines(x, y)
% removeLines  Find sources that lie on lines (trails, bad columns).
%
%   keep = removeLines(x, y) bins the x positions, and separately the y
%   positions, into 1-pixel histograms and flags every bin holding far
%   more sources than chance would give: a satellite trail, a bad column
%   or another line of false sources along an axis. A source is kept
%   only if neither its x bin nor its y bin is flagged.
%
%   Input Arguments
%     x, y - Source positions
%       vectors of the same size, in pixels
%
%   Output Arguments
%     keep - The sources to keep
%       logical vector, the size of x
%
%   Algorithm
%     Section 2.8 of PlateSolvingAlgorithm.md, flux measurement and
%     the final list (line-artifact removal).
%
%   Porting Notes
%     Port of removelines and hist_remove_lines (util/removelines.py)
%     from astrometry.net 0.97 (see flagLineBins for the differences
%     from 0.78). removelines.py reads and writes xylist files; this
%     takes the positions and returns a mask. Its significance option
%     -s is fixed at its default, 100, since solve-field never passes
%     it.
%
%   See also extractStars.

cut = 100;
logCut = -cut;
binWidth = 1;
binOffset = 0.5;

% removelines.py's "if len(T) == 0": nothing to filter.
if isempty(x)
    keep = true(size(x));
    return
end

keepX = flagLineBins(x, binWidth, binOffset, logCut);
keepY = flagLineBins(y, binWidth, binOffset, logCut);
keep = keepX & keepY;

end

function keep = flagLineBins(x, binWidth, binOffset, logCut)
% flagLineBins  Keep the points outside improbably full histogram bins.
%   keep = flagLineBins(x, binWidth, binOffset, logCut) bins x, models
%   the bin counts as Poisson, and drops every point in a bin whose count
%   is too unlikely (log-probability below logCut). keep is the size and
%   orientation of x.
%
%   Port of hist_remove_lines (util/removelines.py), 0.97's version.

inputWasRow = isrow(x);
xColumn = x(:);
n = numel(xColumn);

% Bin edges, matching astrometry.net 0.97's removelines.py:
% "-binoffset + arange(0, max(x)+binwidth+1, binwidth)". numpy.arange(0,
% stop, step) produces ceil(stop/step) points starting at 0.
% removelines.py reads x as float32 from the xylist, and numpy 2 keeps
% max(x)+binwidth+1 in float32, so the stop value is computed in single
% here too. With the "+1"
% the top edge always lies above max(x), so every point falls in a bin.
% (0.78 used "arange(0, max(x)+binwidth, binwidth)", whose top edge could
% fall just below max(x), silently leaving the largest point out of every
% bin.)
upperEdge = single(max(xColumn)) + single(binWidth) + single(1);
nSteps = ceil(double(upperEdge)/binWidth) - 1;
edges = (-binOffset):binWidth:(nSteps*binWidth);
counts = histcounts(xColumn, edges);

% 0.97: only bins holding more than one point count as occupied
% ("counts > 1"; 0.78 used "counts > 0").
occupied = find(counts > 1);
if isempty(occupied)
    keep = true(n, 1);
    if inputWasRow
        keep = keep.';
    end
    return
end

% The Poisson model of the occupied bins' extra counts.
excess = counts(occupied) - 1;
meanK = sum(excess)/numel(occupied);

% removelines.py approximates log(k!) by sum(0:k-1) = k*(k-1)/2, which is
% not the log-factorial; kept, to match its output.
logFactApprox = excess.*(excess - 1)/2;
logPoisson = excess.*log(meanK) - meanK - logFactApprox;

badBins = occupied(logPoisson < logCut);
if isempty(badBins)
    keep = true(n, 1);
    if inputWasRow
        keep = keep.';
    end
    return
end

% The points in a flagged bin.
badLeft = edges(badBins);
badRight = badLeft + binWidth;
isBad = any(xColumn >= badLeft & xColumn < badRight, 2);
keep = ~isBad;

if inputWasRow
    keep = keep.';
end

end

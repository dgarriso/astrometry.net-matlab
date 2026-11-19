function bin = computeXyBinIds(xy, fieldW, fieldH, nBinsWide, nBinsHigh)
% computeXyBinIds  Grid bin of each star.
%
%   bin = computeXyBinIds(xy, fieldW, fieldH, nBinsWide, nBinsHigh) is
%   the 0-based number of the bin of an nBinsWide-by-nBinsHigh grid over
%   the field that each position falls in, numbered row by row
%   (binY*nBinsWide + binX). Positions outside the field go to the
%   nearest edge bin.
%
%   Input Arguments
%     xy - Positions
%       N-by-2 double, in pixels
%     fieldW, fieldH - Field size
%       scalars, in pixels
%     nBinsWide, nBinsHigh - Grid size
%       positive integer scalars
%
%   Output Arguments
%     bin - Bin numbers
%       N-by-1 double, 0-based
%
%   Algorithm
%     Section 5.3 of PlateSolvingAlgorithm.md, uniformize.
%
%   Porting Notes
%     Port of get_xy_bin (solver/verify.c), vectorized over the points.
%
%   See also computeFieldUniformizeBins, verifyHit.
binX = floor(nBinsWide*xy(:, 1)/fieldW);
binX = max(0, min(nBinsWide - 1, binX));
binY = floor(nBinsHigh*xy(:, 2)/fieldH);
binY = max(0, min(nBinsHigh - 1, binY));
bin = binY*nBinsWide + binX;
end

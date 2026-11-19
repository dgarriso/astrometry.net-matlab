function [boxX, boxY] = refinePeak3x3(neighborhood)
% refinePeak3x3  Sub-pixel position of a peak from a 3-by-3 window.
%
%   [boxX, boxY] = refinePeak3x3(neighborhood) fits a parabola along
%   each of the window's 3 rows and 3 columns, fits a line through each
%   set of 3 vertices, and returns where the two lines cross: the
%   peak's position within the window, from 0 to 2 on each axis (1 is
%   the center).
%
%   Input Arguments
%     neighborhood - The window
%       3-by-3 numeric matrix, rounded to single first
%
%   Output Arguments
%     boxX, boxY - Peak position within the window
%       scalars in [0, 2], double holding exact single values; both -1
%       if a parabola is flat, a vertex or the result is outside the
%       window, or the result is not a normal float
%
%   Algorithm
%     Section 2.7 of PlateSolvingAlgorithm.md, centroiding.
%
%   Porting Notes
%     Port of dcen3x3 and dcen3b (util/dcen3x3.c); the six dcen3b fits
%     are vectorized. The C code's variables are float but its constants
%     (0.5, 3., 1.) are double, so under C's promotion rules some steps
%     run in double and are rounded to float on assignment. This port
%     follows those rules step by step, which matches the reference
%     build (-ffp-contract=off) bit for bit; an all-double version
%     differed by 1-3 float32 ulps on 1-2% of centroids.
%
%   See also findObjectPeaks.

boxX = -1;
boxY = -1;
f = single(neighborhood);

% The parabola vertex along each of the 3 rows (x direction) and each of
% the 3 columns (y direction).
[vertexX, okX] = vertex(f(:, 1), f(:, 2), f(:, 3));
[vertexY, okY] = vertex(f(1, :)', f(2, :)', f(3, :)');
if ~all(okX) || ~all(okY)
    return
end

% A line through each set of vertices: x = (y-1) mx + bx and
% y = (x-1) my + by (the C code's mx, bx, my and by are xSlope,
% xIntercept, ySlope and yIntercept here).
xIntercept = single(double((vertexX(1) + vertexX(2)) + vertexX(3))/3);
xSlope = single(double(vertexX(3) - vertexX(1))/2);
yIntercept = single(double((vertexY(1) + vertexY(2)) + vertexY(3))/3);
ySlope = single(double(vertexY(3) - vertexY(1))/2);

% Find the intersection: (mx * (by - my - 1.) + bx) / (1. + mx * my)
fitX = single((double(xSlope)*(double(yIntercept - ySlope) - 1) + double(xIntercept))/(1 + double(xSlope*ySlope)));
fitY = single((double(fitX) - 1)*double(ySlope) + double(yIntercept));

% Check that we are in the box
if (fitX < 0.0) || (fitX > 2.0) || (fitY < 0.0) || (fitY > 2.0)
    return
end
% Check for NaNs, infinities and subnormals (C's isnormal on a float)
if ~isNormalSingle(fitX) || ~isNormalSingle(fitY)
    return
end
boxX = double(fitX);
boxY = double(fitY);
end

function [x, ok] = vertex(f0, f1, f2)
% vertex  The vertex of the parabola through three samples.
%   [x, ok] = vertex(f0, f1, f2) fits a parabola to the float32 samples
%   f0, f1 and f2 at 0, 1 and 2 (column vectors, one parabola per row):
%   a = 0.5*(f2 - 2*f1 + f0), b = f1 - a - f0, x = -0.5*b/a. ok is false
%   where a is 0 or x is outside [0, 2].
%
%   Port of dcen3b (util/dcen3x3.c).
a = single(0.5*double((f2 - 2*f1) + f0));
b = (f1 - a) - f0;
x = single((-0.5*double(b))./double(a));
% As in C: fail if a == 0, or x < 0 or x > 2 (a NaN x passes both).
ok = a ~= 0 & ~(x < 0) & ~(x > 2);
end

function tf = isNormalSingle(v)
% isNormalSingle  True for a finite, normal (not subnormal) single.
tf = isfinite(v) && abs(v) >= realmin("single");
end

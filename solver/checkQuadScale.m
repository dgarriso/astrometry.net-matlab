function pairInfo = checkQuadScale(fieldX, fieldY, A, B, minAB2, maxAB2)
% checkQuadScale  Check the size of a quad's backbone and find its frame.
%
%   pairInfo = checkQuadScale(fieldX, fieldY, A, B, minAB2, maxAB2)
%   computes the squared distance between field stars A and B, the
%   backbone of a quad, and, if it lies within [minAB2, maxAB2], the
%   rotation that defines the quad's code frame.
%
%   Input Arguments
%     fieldX, fieldY - Field star positions
%       N-by-1 double, in pixels
%     A, B - The backbone stars
%       1-based indices into fieldX and fieldY
%     minAB2, maxAB2 - Allowed range of squared backbone length
%       scalars, in pixels squared
%       The range over every index of the current batch; runQuadSearch
%       narrows it per index.
%
%   Output Arguments
%     pairInfo - The backbone
%       struct with these fields (the C code's struct potential_quad):
%       fieldA, fieldB      A and B.
%       scale               Squared A-B distance, in pixels squared.
%       scaleOk             true if scale is within [minAB2, maxAB2].
%       costheta, sintheta  The code-frame rotation; NaN unless scaleOk.
%
%   Algorithm
%     Sections 3.3 and 3.5 of PlateSolvingAlgorithm.md: the geometric
%     construction, and scale and geometric validity constraints.
%
%   Porting Notes
%     Port of check_scale (solver/solver.c).
%
%   See also checkQuadInbox, computeQuadScaleRange, computeQuadCode.

dx = fieldX(B) - fieldX(A);
dy = fieldY(B) - fieldY(A);
scale = dx*dx + dy*dy;

pairInfo.fieldA = A;
pairInfo.fieldB = B;
pairInfo.scale = scale;

if (scale < minAB2) || (scale > maxAB2)
    pairInfo.scaleOk = false;
    pairInfo.costheta = NaN;
    pairInfo.sintheta = NaN;
    return;
end

pairInfo.scaleOk = true;
pairInfo.costheta = (dy + dx)/scale;
pairInfo.sintheta = (dy - dx)/scale;

end

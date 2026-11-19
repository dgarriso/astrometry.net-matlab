function [eligible, xyEligible] = checkQuadInbox(fieldX, fieldY, pairInfo, candidates, codeTolerance)
% checkQuadInbox  Find the stars that can complete a quad.
%
%   [eligible, xyEligible] = checkQuadInbox(fieldX, fieldY, pairInfo,
%   candidates, codeTolerance) puts each candidate star into the code
%   frame of backbone (A, B) and keeps those inside the circle centered
%   at (0.5, 0.5) with radius 1/sqrt(2) plus codeTolerance: the stars
%   that can be a quad's C, D or E star.
%
%   Input Arguments
%     fieldX, fieldY - Field star positions
%       N-by-1 double, in pixels
%     pairInfo - The backbone
%       struct from checkQuadScale, with scaleOk true
%     candidates - Stars to test
%       column vector of 1-based field star indices, not including A
%       and B
%     codeTolerance - Matching distance for quad codes
%       scalar (solveField's CodeTolerance)
%
%   Output Arguments
%     eligible - Stars inside the circle
%       logical vector, the same size as candidates
%     xyEligible - Their code-frame positions
%       K-by-2 double, [x y], in the order of candidates(eligible)
%
%   Algorithm
%     Section 3.5 of PlateSolvingAlgorithm.md, the extras' bounding
%     region ("in box").
%
%   Porting Notes
%     Port of check_inbox (solver/solver.c), vectorized over the
%     candidates; the C code tests one star at a time.
%
%   See also checkQuadScale, selectQuadCandidates.

starAX = fieldX(pairInfo.fieldA);
starAY = fieldY(pairInfo.fieldA);

dx = fieldX(candidates) - starAX;
dy = fieldY(candidates) - starAY;

% Each candidate's position in the (A,B) code frame.
x = dx*pairInfo.costheta + dy*pairInfo.sintheta;
y = -dx*pairInfo.sintheta + dy*pairInfo.costheta;

% (x-1/2)^2 + (y-1/2)^2 <= (1/sqrt(2) + codetol)^2, rearranged as in
% check_inbox.
boxTest = (x.^2 - x) + (y.^2 - y);
eligible = boxTest <= codeTolerance*(sqrt(2) + codeTolerance);

xyEligible = [x(eligible), y(eligible)];

end

function [matchObj, dbgTrace] = tweakWcs(matchObj, field, searchParams, indexJitter, targetOrder, verifySip)
% tweakWcs  Refine the WCS of a match and update the match.
%
%   [matchObj, dbgTrace] = tweakWcs(matchObj, field, searchParams,
%   indexJitter, targetOrder, verifySip) refines the match's WCS with
%   refineSipWcs and, if that succeeds, puts the result in the match.
%   handleQuadHit calls it twice: an order-1 tune-up of a match that is
%   promising but not yet good enough, and the final tweak, at
%   TweakOrder, of a match that is accepted.
%
%   Input Arguments
%     matchObj - The match
%       MatchObj struct, after verifyHit (uses field, wcs and refxyz)
%     field - The field
%       struct from preprocessField, as solverEngine completes it (uses
%       xy, width, height and crpix)
%     searchParams - Search settings
%       struct with fields verifyPix, distractorRatio, logBail,
%       tweakAOrder and tweakAPOrder
%     indexJitter - Positional error of the index stars
%       scalar, in arcseconds; handleQuadHit passes 0 for the tune-up
%       and the index's JITTER for the final tweak
%     targetOrder - SIP order to reach
%       positive integer scalar (1 for the tune-up)
%     verifySip - A SIP WCS to start from
%       sip_t struct, or []; only given when verifying an existing WCS,
%       never in a search
%
%   Output Arguments
%     matchObj - The match
%       Unchanged if refineSipWcs fails (a normal outcome). Otherwise
%       sip, wcs (sip.wcstan), theta, matchodds, logodds, nmatch,
%       nconflict, ndistractor, objsTried, scale and nbest are updated.
%       radius and radiusDeg are not, as in matchobj_compute_derived.
%     dbgTrace - The annealing steps
%       struct array, from refineSipWcs
%
%   Algorithm
%     Sections 5.8 and 6.6 of PlateSolvingAlgorithm.md: the tune-up
%     zone and the iterative tweak refinement loop.
%
%   Porting Notes
%     Port of solver_tweak2 (solver/solver.c) and
%     matchobj_compute_derived (util/matchobj.c).
%
%   See also refineSipWcs, handleQuadHit.

thetaDistractor = -1;
thetaConflict = -2;

tweakAOrder = searchParams.tweakAOrder;
tweakAPOrder = searchParams.tweakAPOrder;

% Start from the given SIP WCS, or from the match's TAN WCS at order 1.
if ~isempty(verifySip)
    startWcs = padSipOrder(verifySip, tweakAOrder, tweakAPOrder);
    startOrder = min(verifySip.a_order, tweakAOrder);
else
    startOrder = 1;
    startWcs = sipWrapTan(matchObj.wcs, tweakAOrder, tweakAPOrder);
end

[sip, sipMatch, dbgTrace] = refineSipWcs(matchObj, indexJitter, startWcs, startOrder, ...
    targetOrder, field, searchParams);

if isempty(sip)
    return; % C: mo->sip stays NULL and mo is unchanged
end

matchObj.sip = sip;
matchObj.wcs = sip.wcstan;
matchObj.theta = sipMatch.theta;
matchObj.matchodds = sipMatch.odds;
matchObj.logodds = sipMatch.logOdds;

% verify_count_hits on the mapped theta, as in the C code (mo->theta is
% newtheta by now, and the sentinels are unchanged by the mapping).
[nMatch, nConflict, nDistractor] = countMatchResults(sipMatch.theta, sipMatch.bestIndex, ...
    thetaDistractor, thetaConflict);
matchObj.nmatch = nMatch;
matchObj.nconflict = nConflict;
matchObj.ndistractor = nDistractor;

% matchobj_compute_derived (util/matchobj.c), as at the end of verifyHit.
matchObj.objsTried = max(matchObj.field);
matchObj.scale = tanPixelScale(matchObj.wcs);
matchObj.nbest = nMatch + nDistractor + nConflict;

end

function sip = sipWrapTan(wcs, aOrder, inverseOrder)
% sipWrapTan  A TAN WCS as a sip_t with zero SIP terms of given orders.
%   sip = sipWrapTan(wcs, aOrder, inverseOrder) wraps wcs with all SIP
%   coefficients 0 and the orders set to aOrder and inverseOrder, as
%   solver_tweak2 always sets them.
%
%   Port of sip_wrap_tan (util/sip.c) and solver_tweak2's order lines.
sip.wcstan = wcs;
sip.a_order = aOrder;
sip.b_order = aOrder;
sip.ap_order = inverseOrder;
sip.bp_order = inverseOrder;
sip.a = zeros(aOrder + 1);
sip.b = zeros(aOrder + 1);
sip.ap = zeros(inverseOrder + 1);
sip.bp = zeros(inverseOrder + 1);
end

function sip = padSipOrder(sip, aOrder, inverseOrder)
% padSipOrder  Set the orders of a SIP WCS, keeping its coefficients.
%   sip = padSipOrder(sip, aOrder, inverseOrder) sets the orders as
%   solver_tweak2 does for a given verifysip, truncating or zero-padding
%   the coefficient matrices; the C code's fixed-size arrays need no
%   padding.
sip.a = padMatrix(sip.a, aOrder+1);
sip.b = padMatrix(sip.b, aOrder+1);
sip.ap = padMatrix(sip.ap, inverseOrder+1);
sip.bp = padMatrix(sip.bp, inverseOrder+1);
sip.a_order = aOrder;
sip.b_order = aOrder;
sip.ap_order = inverseOrder;
sip.bp_order = inverseOrder;
end

function matrix = padMatrix(matrix, n)
% padMatrix  Truncate or zero-pad a square matrix to n-by-n.
if size(matrix, 1) >= n
    matrix = matrix(1:n, 1:n);
    return;
end
padded = zeros(n);
padded(1:size(matrix, 1), 1:size(matrix, 2)) = matrix;
matrix = padded;
end

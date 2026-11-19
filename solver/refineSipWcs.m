function [sip, sipMatch, dbgTrace] = refineSipWcs(matchObj, indexJitter, startWcs, startOrder, ...
    sipOrder, field, searchParams)
% refineSipWcs  Refine a WCS to a TAN-SIP solution by annealing.
%
%   [sip, sipMatch, dbgTrace] = refineSipWcs(matchObj, indexJitter,
%   startWcs, startOrder, sipOrder, field, searchParams) refines the WCS
%   of a match by repeatedly matching the field stars to the index stars
%   and refitting. For each SIP order from startOrder to sipOrder, it
%   runs 100 steps with gamma = 0.9^step (0 on the last step); in each:
%     1. Project the index stars into the image through the current
%        WCS and keep those inside it.
%     2. Give each field star a positional error that grows with its
%        distance from the fit center, scaled by gamma, so the match
%        starts near the quad and spreads over the field.
%     3. Keep the stars within the radius of relevance and score them
%        (scoreStarMatches).
%     4. Refit the WCS to the matched pairs (fitSipWcs), weighted by
%        their log-odds; with a fixed CRPIX, refit the TAN part first
%        (fitTanWcs).
%   A last scoring with gamma 1 gives the result.
%
%   Input Arguments
%     matchObj - The match
%       MatchObj struct with fields field (the quad's field stars) and
%       refxyz (the index stars, unit vectors)
%     indexJitter - Positional error of the index stars
%       scalar, in arcseconds
%     startWcs - The starting WCS
%       sip_t struct
%     startOrder - First SIP order
%       positive integer scalar (1 unless refining a given SIP WCS)
%     sipOrder - Last SIP order
%       positive integer scalar (1 for the tune-up, TweakOrder for the
%       final tweak)
%     field - The field
%       struct from preprocessField, as solverEngine completes it (uses
%       xy, width, height and crpix, which is [] unless CRPIX is fixed)
%     searchParams - Search settings
%       struct with fields verifyPix (positional error of the field
%       stars, in pixels), distractorRatio, logBail and tweakAPOrder
%
%   Output Arguments
%     sip - The refined WCS
%       sip_t struct, or [] if at some step no index star projects into
%       the image or fewer than 2 stars match (a normal outcome, not an
%       error)
%     sipMatch - The final matching
%       struct with these fields:
%       theta      For each field star, the row of matchObj.refxyz it
%                  matched, or a sentinel (see expandMatchResults).
%       odds       Each field star's log-odds contribution.
%       logOdds    The final log-odds.
%       bestIndex  Position of the best log-odds in the final scoring
%                  order, for countMatchResults.
%       theta and odds are [] and logOdds and bestIndex NaN if sip is
%       [] or no index star projects at the end.
%     dbgTrace - One entry per annealing step
%       struct array with fields order, step, gamma, logodds, nmatch,
%       nconflict and ndistractor, for comparing with the C solver's
%       "Annealing" log lines; not part of the C interface
%
%   Algorithm
%     Section 6.6 of PlateSolvingAlgorithm.md, the iterative tweak
%     refinement loop.
%
%   Porting Notes
%     Port of tweak2 (solver/tweak2.c) and of verify_star_lists_ror
%     (solver/verify.c), which reuses the scoring functions of
%     verification (scoreStarMatches, expandMatchResults,
%     computeRelevanceRadius2). The quad center and radius come from
%     computeQuadCenter, as solver_tweak2 computes them.
%
%     The index stars are kept as unit vectors. tweak2 gets them as RA
%     and Dec and converts them back on every step; the one conversion
%     that matters, the RA/Dec round trip that normalizes the stored
%     vectors, is done once at the start. Near a pole that round trip
%     moves a star by up to 0.05 pixel, so it cannot be skipped.
%
%     tweak2's testperm argument is read only in a debug-plot block
%     that is compiled out, so it is not ported. Its log-odds
%     stop-looking threshold is always HUGE_VAL, so Inf is passed.
%
%   See also tweakWcs, fitSipWcs, scoreStarMatches.

thetaDistractor = -1;
thetaConflict = -2;

fieldXY = field.xy;
W = field.width;
H = field.height;
crpix = field.crpix;
fieldJitter = searchParams.verifyPix;
sipInvOrder = searchParams.tweakAPOrder;

[quadCenter, quadR2] = computeQuadCenter(fieldXY, matchObj.field);

% solver_tweak2 hands tweak2 the index stars as RA,Dec
% (xyzarr2radecdegarr), and tweak2 turns each back into xyz
% (radecdeg2xyzarr) to project and fit it (see the help).
[refRa, refDec] = xyzToRadec(matchObj.refxyz);
indexXyz = radecToXyz(refRa, refDec);

% The starting WCS, with the image size if it has none.
sipOut = startWcs;
if sipOut.wcstan.imagew == 0
    sipOut.wcstan.imagew = W;
end
if sipOut.wcstan.imageh == 0
    sipOut.wcstan.imageh = H;
end

fitCenter = quadCenter;
sip = [];
sipMatch = struct("theta", [], "odds", [], "logOdds", NaN, "bestIndex", NaN);
dbgTrace = struct("order", {}, "step", {}, "gamma", {}, "logodds", {}, ...
    "nmatch", {}, "nconflict", {}, "ndistractor", {});

% Annealing: for each SIP order, 100 steps with gamma = 0.9^step (0 at
% the last step).
nSteps = 100;

for order = startOrder:sipOrder
    for step = 0:(nSteps - 1)
        stepGamma = 0.9^step;
        if step == nSteps - 1
            stepGamma = 0;
        end

        [inBoxIds, indexPixIn] = projectInsideImage(indexXyz, sipOut);
        nInBox = numel(inBoxIds);
        if nInBox == 0
            return; % C: sip_free and return NULL
        end

        indexScale = tanPixelScale(sipOut.wcstan);
        indexJitterPix = indexJitter/indexScale;

        % Each field star's positional variance: the field and index
        % jitter, growing with the distance from the fit center, scaled by
        % gamma.
        fieldR2 = sum((fieldXY - fitCenter).^2, 2);
        fieldSigma2 = (fieldJitter^2 + indexJitterPix^2)*(1 + stepGamma*fieldR2/quadR2);

        [fitTheta, fitOdds, stepLogOdds, stepBestIndex, refPerm] = verifyStarListsRor(indexPixIn, fieldSigma2, ...
            fitCenter, quadR2, field, searchParams);

        % For dbgTrace only.
        [nMatchDbg, nConflictDbg, nDistractorDbg] = countMatchResults(fitTheta, stepBestIndex, ...
            thetaDistractor, thetaConflict);
        traceEntry = struct("order", order, "step", step, "gamma", stepGamma, ...
            "logodds", stepLogOdds, "nmatch", nMatchDbg, "nconflict", nConflictDbg, "ndistractor", nDistractorDbg);
        dbgTrace(end+1) = traceEntry; %#ok<AGROW> at most 100 entries per SIP order

        [matchXyz, matchXY, weight, nMatch] = buildMatches(fitTheta, fitOdds, ...
            refPerm, fieldXY, indexXyz, inBoxIds);

        if nMatch < 2
            return; % C: sip_free and return NULL
        end

        % The next step's center: the weighted centroid of the matches.
        fitCenter = (weight'*matchXY)/sum(weight);

        sipOut.a_order = order;
        sipOut.b_order = order;
        sipOut.ap_order = sipInvOrder;
        sipOut.bp_order = sipInvOrder;

        % With a fixed CRPIX, refit the TAN part at it first, twice, as
        % tweak2 does; then refit the SIP WCS to the matched pairs.
        if ~isempty(crpix)
            [wcsTemp] = fitTanWcs(matchXyz, matchXY, weight, crpix, sipOut.wcstan);
            [sipOut.wcstan] = fitTanWcs(matchXyz, matchXY, weight, crpix, wcsTemp);
        end

        sipOut = fitSipWcs(matchXyz, matchXY, weight, sipOut.wcstan, order, sipInvOrder);
        sipOut.wcstan.imagew = W;
        sipOut.wcstan.imageh = H;
    end
end

% The final log-odds, with gamma fixed at 1, from the final sipOut and
% fitCenter, as tweak2 ends.
stepGamma = 1.0;
[inBoxIds, indexPixIn] = projectInsideImage(indexXyz, sipOut);
nInBox = numel(inBoxIds);
if nInBox == 0
    sip = sipOut;
    return;
end
indexScale = tanPixelScale(sipOut.wcstan);
indexJitterPix = indexJitter/indexScale;
fieldR2 = sum((fieldXY - fitCenter).^2, 2);
fieldSigma2 = (fieldJitter^2 + indexJitterPix^2)*(1 + stepGamma*fieldR2/quadR2);

[fitTheta, fitOdds, stepLogOdds, stepBestIndex, refPerm] = verifyStarListsRor(indexPixIn, fieldSigma2, ...
    fitCenter, quadR2, field, searchParams);

% Map each match back to its row of the index stars, through the RoR
% order and the inside-image cut (tweak2's indexin[refperm[theta]]).
newTheta = fitTheta;
isMatched = fitTheta > 0;
newTheta(isMatched) = inBoxIds(refPerm(fitTheta(isMatched)));

sipMatch.theta = newTheta;
sipMatch.odds = fitOdds;
sipMatch.logOdds = stepLogOdds;
sipMatch.bestIndex = stepBestIndex;
sip = sipOut;

end

% =========================================================================
function [inBoxIds, indexPixIn] = projectInsideImage(indexXyz, sip)
% projectInsideImage  The index stars that project into the image.
%   [inBoxIds, indexPixIn] = projectInsideImage(indexXyz, sip) projects
%   the index stars through sip and keeps those inside its image.
%
%   Port of tweak2's loop of sip_radec2pixelxy (here
%   projectXyzToPixelTan and removeSipDistortion, from unit vectors)
%   and sip_pixel_is_inside_image.
[tanXY, ok] = projectXyzToPixelTan(indexXyz, sip.wcstan);
[X, Y] = removeSipDistortion(sip, tanXY(:, 1), tanXY(:, 2));
inside = ok & X >= 1 & X <= sip.wcstan.imagew & Y >= 1 & Y <= sip.wcstan.imageh;
inBoxIds = find(inside);
indexPixIn = [X(inBoxIds), Y(inBoxIds)];
end

% =========================================================================
function [fitTheta, fitOdds, logOdds, bestIndex, refPerm] = verifyStarListsRor(indexPixIn, ...
    fieldSigma2, qc, quadR2, field, searchParams)
% verifyStarListsRor  Keep the stars near the quad and score them.
%   [fitTheta, fitOdds, logOdds, bestIndex, refPerm] =
%   verifyStarListsRor(indexPixIn, fieldSigma2, qc, quadR2, field,
%   searchParams) keeps the field and index stars within the radius of
%   relevance of the quad center qc, a plain distance cut (unlike
%   verifyHit's, there is no uniformizing), and scores them. refPerm is
%   the order of the index stars: those kept, then those dropped.
%
%   Port of verify_star_lists_ror (solver/verify.c).

% tweak2 passes sigma^2 = sp->verify_pix^2 as pix2 (fieldJitter^2 in
% refineSipWcs).
thetaFiltered = -3;
fieldXY = field.xy;
W = field.width;
H = field.height;
distractors = searchParams.distractorRatio;
pix2 = searchParams.verifyPix^2;
nField = size(fieldXY, 1);

nInBox = size(indexPixIn, 1);
ror2 = computeRelevanceRadius2(quadR2, W*H, distractors, nInBox, pix2);

% The field stars within the radius of relevance.
testGoodIds = find(sum((fieldXY - qc).^2, 2) < ror2);

% Effective area from a grid of about 100 bins (the C code's NB = 100),
% not from the uniformize bins verifyHit uses.
nBinsTarget = 100;
nBinsX = ceil(W/sqrt(W*H)*sqrt(nBinsTarget));
nBinsY = ceil(H/sqrt(W*H)*sqrt(nBinsTarget));
stepX = W/nBinsX;
stepY = H/nBinsY;
[gridI, gridJ] = ndgrid(0:nBinsX-1, 0:nBinsY-1);
binX = stepX/2 + gridI(:)*stepX;
binY = stepY/2 + gridJ(:)*stepY;
nGoodBins = sum((binX - qc(1)).^2 + (binY - qc(2)).^2 < ror2);
effectiveArea = W*H*nGoodBins/(nBinsX*nBinsY);

% The index stars within it, and those outside.
refGoodIds = find(sum((indexPixIn - qc).^2, 2) < ror2);
refMask = true(nInBox, 1);
refMask(refGoodIds) = false;
refExcludedIds = find(refMask);

nRef = numel(refGoodIds);
if nRef > 0
    % The lists to score, with verifyHit's verifyState field names.
    starLists = struct("testGoodIds", testGoodIds, "testSigma2", fieldSigma2, ...
        "refGoodIds", refGoodIds, "refXyAll", indexPixIn);
    matchScore = scoreStarMatches(starLists, fieldXY, effectiveArea, distractors, ...
        searchParams.logBail, Inf);
    logOdds = matchScore.logOdds;
    bestIndex = matchScore.bestIndex;

    % The C code's refperm: the index stars kept, then those dropped.
    % expandMatchResults gives each match as a position in this order,
    % so callers map it back through refPerm (tweak2's
    % indexin[refperm[theta[i]]]).
    finalRefOrder = [refGoodIds; refExcludedIds];
    refPerm = finalRefOrder;
    [fitTheta, fitOdds] = expandMatchResults(matchScore, starLists, nField, finalRefOrder);
else
    logOdds = -Inf;
    bestIndex = NaN;
    refPerm = (1:nInBox)';
    fitTheta = thetaFiltered*ones(nField, 1);
    fitOdds = -Inf(nField, 1);
end

end

% =========================================================================
function [matchXyz, matchXY, weight, nMatch] = buildMatches(fitTheta, fitOdds, ...
    refPerm, fieldXY, indexXyz, inBoxIds)
% buildMatches  The matched pairs and their weights.
%   [matchXyz, matchXY, weight, nMatch] = buildMatches(fitTheta,
%   fitOdds, refPerm, fieldXY, indexXyz, inBoxIds) gives each matched
%   field star's position, its index star's unit vector and a weight
%   from its log-odds.
%
%   Port of tweak2's "Weights:" loop (solver/tweak2.c).
isMatched = fitTheta > 0;
origIndexIds = inBoxIds(refPerm(fitTheta(isMatched)));
matchXyz = indexXyz(origIndexIds, :);
matchXY = fieldXY(isMatched, :);
weight = verifyLogOddsToWeight(fitOdds(isMatched));
nMatch = size(matchXY, 1);
end

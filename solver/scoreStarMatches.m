function matchScore = scoreStarMatches(verifyState, fieldXY, effectiveArea, distractors, logBail, ...
    logStopLooking)
% scoreStarMatches  Score the field stars against the index stars.
%
%   matchScore = scoreStarMatches(verifyState, fieldXY, effectiveArea,
%   distractors, logBail, logStopLooking) is the Bayesian test of a
%   match. It takes the field stars one at a time, in order, finds the
%   nearest index star to each, and adds that star's log-odds: the log
%   of how much likelier its position is if the WCS is right than if
%   the star landed there by chance. A field star that claims an index
%   star another field star already has is a conflict; the better of the
%   two keeps it, which can change earlier stars' contributions. The
%   test stops early when the running log-odds falls below logBail or
%   rises above logStopLooking.
%
%   The scoring loop is inherently sequential. The nearest-neighbor
%   search that feeds it is not, so it is done in blocks of 256 field
%   stars, computed only when the loop reaches them; most matches are
%   rejected within the first block.
%
%   Input Arguments
%     verifyState - The star lists to score
%       struct with fields testGoodIds (field stars, in scoring order),
%       testSigma2 (squared positional error of each field star, by
%       field star number), refGoodIds (index stars) and refXyAll
%       (index star positions, by index star number)
%     fieldXY - Field star positions
%       N-by-2 double, in pixels
%     effectiveArea - Area the field stars are spread over
%       scalar, in pixels squared
%     distractors - Fraction of field stars expected to have no match
%       scalar (the solver's distractor ratio)
%     logBail, logStopLooking - Log-odds at which to stop
%       scalars; refineSipWcs passes Inf for logStopLooking
%
%   Output Arguments
%     matchScore - The result
%       struct with these fields:
%       logOdds        Best running log-odds.
%       bestIndex      Position (in testGoodIds) of the best.
%       thetaLocal     For each scored field star, the index star it
%                      matched (from refGoodIds), -1 for a distractor
%                      or -2 for a conflict; 0 if never reached.
%       allOdds        Each scored field star's log-odds contribution.
%       worstLogOdds   Worst running log-odds up to bestIndex.
%       iBailed, iStopped
%                      Position where the test bailed out or stopped,
%                      or NaN.
%
%   Algorithm
%     Sections 5.1 to 5.7 of PlateSolvingAlgorithm.md: the two
%     hypotheses, the per-star probability models and log-odds, and the
%     sequential test.
%
%   Porting Notes
%     Port of real_verify_star_lists (solver/verify.c), with logd_at
%     inline. The C code finds each field star's nearest index star with
%     a k-d tree; this computes squared distances to every index star
%     directly, which is faster for the few dozen index stars a match
%     has.
%
%   See also verifyHit, refineSipWcs, expandMatchResults.

% matchScore is a copy of a persistent template with every field
% overwritten: about 3 us per call, against 8 us for a struct(...)
% literal.
persistent template
if isempty(template)
    template = struct("logOdds", 0, "bestIndex", 0, "thetaLocal", [], "allOdds", [], ...
        "worstLogOdds", 0, "iBailed", 0, "iStopped", 0);
end

thetaDistractor = -1;
thetaConflict = -2;

testGoodIds = verifyState.testGoodIds;
testSigma2 = verifyState.testSigma2;
refGoodIds = verifyState.refGoodIds;
nTest = numel(testGoodIds);
nRef = numel(refGoodIds);

refPts = verifyState.refXyAll(refGoodIds, :);
queryPts = fieldXY(testGoodIds, :);

% nnDist2All and nnIdAll are filled chunkSize rows at a time, when the
% loop reaches them. Each row is independent of the others and of the
% loop's state, so the result is the same as computing them all first.
chunkSize = 256; % above where 99% of matches bail out
nnDist2All = zeros(nTest, 1);
nnIdAll = zeros(nTest, 1);
geomComputedUpTo = 0;

refMatches = zeros(nRef, 1); % the field star (loop index) matched to each index star, or 0
refLogProbs = -Inf(nRef, 1);
thetaLocal = zeros(nTest, 1);
allOdds = zeros(nTest, 1);

% The density of a star placed by chance: uniform over the area.
logBackground = log(1.0/effectiveArea);
nonDistractor = 1.0 - distractors; % loop-invariant part of logd_at
runningWorst = 0;
bestLogOdds = -Inf;
worstAtBest = -Inf;
bestIndex = NaN;
runningLogOdds = 0.0;
nMatched = 0;
iBailed = NaN;
iStopped = NaN;

for i = 1:nTest
    if i > geomComputedUpTo
        chunkEnd = min(geomComputedUpTo + chunkSize, nTest);
        rows = (geomComputedUpTo + 1):chunkEnd;
        % One expression, without dx and dy temporaries: the same
        % arithmetic, about 15-20% faster.
        [nnDist2All(rows), nnIdAll(rows)] = min( ...
            (queryPts(rows, 1) - refPts(:, 1)').^2 + (queryPts(rows, 2) - refPts(:, 2)').^2, [], 2);
        geomComputedUpTo = chunkEnd;
    end

    testIndex = testGoodIds(i);
    sigma2 = testSigma2(testIndex);

    % The log density of this star with no match (logd_at): uniform,
    % weighted by the distractor fraction plus the share of index stars
    % already matched.
    logDistractor = log(distractors + nonDistractor*nMatched/nRef) + logBackground;

    % The log density of a match to the nearest index star, if it is
    % within 5 sigma: a Gaussian of variance sigma2, shared among the
    % nRef index stars.
    nnId = nnIdAll(i);
    dist2 = nnDist2All(i);
    if dist2 > sigma2*25.0
        refIndex = NaN;
        logForeground = -Inf;
    else
        refIndex = nnId;
        logGaussMax = log((1.0 - distractors)/(2.0*pi*sigma2*nRef));
        logForeground = logGaussMax - dist2/(2.0*sigma2);
    end

    % The likelier of the two: a distractor, or a match.
    if logForeground < logDistractor
        logForeground = logDistractor;
        thetaLocal(i) = thetaDistractor;
    else
        if refMatches(refIndex) ~= 0
            % The index star is already matched, to field star oldTest.
            % Compare keeping that match (this star then counts as a
            % distractor) with switching it to this star: the earlier
            % star then counts as a distractor instead, and every
            % unmatched star scored in between had one fewer index star
            % matched before it, so its distractor term changes.
            oldTest = refMatches(refIndex);
            oldForeground = refLogProbs(refIndex);
            keepForeground = logDistractor;
            switchForeground = logForeground;
            nMatchedBefore = 0;
            for j = 1:oldTest-1
                if thetaLocal(j) > 0
                    nMatchedBefore = nMatchedBefore + 1;
                end
            end
            switchForeground = switchForeground + ...
                ((log(distractors + nonDistractor*nMatchedBefore/nRef) + logBackground) - oldForeground);
            for j = oldTest:i-1
                if thetaLocal(j) < 0
                    switchForeground = switchForeground + ...
                        ((log(distractors + nonDistractor*nMatchedBefore/nRef) + logBackground) - ...
                         (log(distractors + nonDistractor*(nMatchedBefore + 1)/nRef) + logBackground));
                else
                    nMatchedBefore = nMatchedBefore + 1;
                end
            end

            % Switch (the earlier star becomes a conflict), or keep (this
            % star is the conflict).
            if switchForeground > keepForeground
                thetaLocal(oldTest) = thetaConflict;
                thetaLocal(i) = refGoodIds(refIndex);
                refMatches(refIndex) = i;
                refLogProbs(refIndex) = logForeground;
                logForeground = switchForeground;
            else
                logForeground = keepForeground;
                thetaLocal(i) = thetaConflict;
            end
        else
            % A new match.
            refMatches(refIndex) = i;
            refLogProbs(refIndex) = logForeground;
            thetaLocal(i) = refGoodIds(refIndex);
            nMatched = nMatched + 1;
        end
    end

    % This star's log-odds: its log density against the chance one.
    runningLogOdds = runningLogOdds + (logForeground - logBackground);
    allOdds(i) = logForeground - logBackground;

    if runningLogOdds < logBail
        iBailed = i;
        break;
    end

    % Keep the best running log-odds, and the worst before it.
    runningWorst = min(runningWorst, runningLogOdds);

    if runningLogOdds > bestLogOdds
        bestLogOdds = runningLogOdds;
        bestIndex = i;
        worstAtBest = runningWorst;
    end

    if runningLogOdds > logStopLooking
        iStopped = i;
        break;
    end
end

matchScore = template;
matchScore.logOdds = bestLogOdds;
matchScore.bestIndex = bestIndex;
matchScore.thetaLocal = thetaLocal;
matchScore.allOdds = allOdds;
matchScore.worstLogOdds = worstAtBest;
matchScore.iBailed = iBailed;
matchScore.iStopped = iStopped;

end

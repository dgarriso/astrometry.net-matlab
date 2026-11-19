function [matchObj, uniformizeCache] = verifyHit(indexInfo, matchObj, field, searchParams, logAccept, ...
    dedupExcludedIds, uniformizeCache)
% verifyHit  Test a match by scoring all the field stars against the
%   index stars.
%
%   [matchObj, uniformizeCache] = verifyHit(indexInfo, matchObj, field,
%   searchParams, logAccept, dedupExcludedIds, uniformizeCache) checks
%   the WCS fitted to one matching quad:
%     1. Find the index stars within the match's radius of its center,
%        project them into the image, keep those inside it, and sort
%        them by sweep number (brightness).
%     2. Drop the quad's own stars, from both lists.
%     3. Give each field star a positional error that grows with its
%        distance from the quad.
%     4. Drop duplicate field stars, uniformize the field stars over a
%        grid, and keep only the stars, field and index, within the
%        radius of relevance of the quad.
%     5. Score the field stars against the index stars
%        (scoreStarMatches).
%   If the log-odds reach logAccept, the match is filled in with the
%   counts and the star-by-star correspondence.
%
%   Input Arguments
%     indexInfo - The index of the match
%       struct with fields handle (from openIndexHandle) and cutnside
%       (from readIndexScaleInfo)
%     matchObj - The match
%       MatchObj struct with fields center (1-by-3 unit vector), radius
%       (chord length), radiusDeg, dimquads, field (the quad's 1-based
%       field stars), star (the quad's index star IDs), scale
%       (arcseconds per pixel), wcs (tan_t), and:
%       pix2             Squared positional error, in pixels squared,
%                        set once per quad by runQuadSearch and kept
%                        through the tune-up.
%       sip              The TAN-SIP solution to verify instead of wcs,
%                        or []. The tune-up verifies its tweaked SIP
%                        solution this way.
%       prefetchedStars  The index stars of step 1, as queryIndexStars
%                        returns them, or [] to query them here. Set by
%                        runQuadSearch, which fetches them for a whole
%                        lookup's matches at once.
%     field - The field
%       struct from preprocessField, as solverEngine completes it (uses
%       xy, width, height, doUniformize, doRor and
%       matchAstrometrySort)
%     searchParams - Search settings
%       struct with fields distractorRatio, logBail and logStopLooking
%     logAccept - Log-odds needed to fill in the match
%       scalar: the smaller of the keep and tune-up thresholds for the
%       first verification, the keep threshold after a tune-up
%     dedupExcludedIds - Duplicate field stars to drop
%       column vector, from computeFieldDedupExclusions; zeros(0,1) for
%       none
%     uniformizeCache - Field star groupings by grid
%       cell array, passed in and out (see computeFieldUniformizeBins);
%       {} at first
%
%   Output Arguments
%     matchObj - The match, with these fields set
%       logodds, worstlogodds, nfield and nindex always; and, only if
%       logodds >= logAccept, nmatch, nconflict, ndistractor, theta
%       (each field star's index star, or a sentinel; see
%       expandMatchResults), matchodds, refxyz, refxy, refstarid,
%       testperm, objsTried and nbest. A match with no index stars to
%       test gets logodds -Inf.
%     uniformizeCache - The grouping cache
%       cell array
%
%   Algorithm
%     Part 5 of PlateSolvingAlgorithm.md, verification: uniformize
%     (section 5.3) and matching radius (5.6) here, and the scoring
%     (5.1 to 5.7) in scoreStarMatches.
%
%   Porting Notes
%     Port of verify_hit (solver/verify.c) and the functions it calls,
%     as local functions named after them. The index stars are fetched
%     as verify_hit's own inline code does; verify_get_index_stars is
%     not used by the C code. fake_match is false and
%     distance_from_quad_bonus is true, as in every call from the
%     solver.
%
%     The excluded field and index stars come after the scored ones in
%     testperm, refxy and refstarid, as in the C code, but in a simpler
%     order (quad stars, then stars outside the radius of relevance,
%     each ascending). Nothing reads that order.
%
%   See also handleQuadHit, scoreStarMatches, computeFieldDedupExclusions,
%   computeFieldUniformizeBins, computeRelevanceRadius2.

thetaDistractor = -1;
thetaConflict = -2;

fieldXY = field.xy;
nStars = size(fieldXY, 1);
fieldW = field.width;
fieldH = field.height;

% solver_handle_hit (solver.c) sets the image size of the WCS just
% before it calls verify_hit; fit_tan_wcs leaves it 0.
matchObj.wcs.imagew = fieldW;
matchObj.wcs.imageh = fieldH;

% --- Index stars, as verify_hit's inline code fetches them --------------
verifyState = retrieveIndexStarsForVerify(indexInfo.handle, matchObj, field.matchAstrometrySort);

if verifyState.nRefAll == 0
    matchObj = setNullMo(matchObj);
    return;
end
nRefImage = verifyState.nRefImage;
matchObj.nindex = nRefImage; % before the quad and RoR filtering, as in C

if nRefImage == 0
    matchObj = setNullMo(matchObj);
    return;
end

% --- Remove the index stars of the matched quad --------------------------
refStarIdAll = verifyState.refStarIdAll;
refGoodIds = verifyState.refGoodIds;
isQuadStar = ismember(refStarIdAll(refGoodIds), matchObj.star);
quadRemovedRef = refGoodIds(isQuadStar);
verifyState.refGoodIds = refGoodIds(~isQuadStar);

if isempty(verifyState.refGoodIds)
    matchObj = setNullMo(matchObj);
    return;
end

% --- Quad center (needed by compute_sigma2s and verify_apply_ror) -------
[quadCenter, quadR2] = computeQuadCenter(fieldXY, matchObj.field);
verifyState.quadCenter = quadCenter;
verifyState.quadR2 = quadR2;

% --- Each field star's positional variance: pix2, growing with the -----
% squared distance from the quad center (verify_compute_sigma2s, do_gamma)
fieldR2 = sum((fieldXY - quadCenter).^2, 2);
verifyState.testSigma2 = matchObj.pix2*(1 + fieldR2/quadR2);
verifyState.dedupExcludedIds = dedupExcludedIds;

[verifyState, effectiveArea, uniformizeCache] = verifyApplyRor(verifyState, matchObj, field, ...
    searchParams, indexInfo, uniformizeCache);

if verifyState.nRef == 0 || isempty(verifyState.testGoodIds)
    matchObj = setNullMo(matchObj);
    return;
end

% --- real_verify_star_lists: the Bayesian scoring core ------------------
matchScore = scoreStarMatches(verifyState, fieldXY, effectiveArea, searchParams.distractorRatio, ...
    searchParams.logBail, searchParams.logStopLooking);

logOdds = matchScore.logOdds;
matchObj.logodds = logOdds;
matchObj.worstlogodds = matchScore.worstLogOdds;
matchObj.nfield = nStars;
% matchObj.nindex already set above.

% Below logAccept only the log-odds are kept, as in C.
if logOdds < logAccept
    return;
end

[nMatch, nConflict, nDistractor] = countMatchResults(matchScore.thetaLocal, matchScore.bestIndex, ...
    thetaDistractor, thetaConflict);
matchObj.nmatch = nMatch;
matchObj.nconflict = nConflict;
matchObj.ndistractor = nDistractor;

% The index stars in their final order: scored, then outside the radius
% of relevance, then the quad's own.
finalRefOrder = [verifyState.refGoodIds; verifyState.rorRemovedRef; quadRemovedRef];

[fitTheta, fitOdds, excludedFieldIds] = expandMatchResults(matchScore, verifyState, nStars, finalRefOrder);

% The quad's own stars match their index stars by construction (log-odds
% Inf).
for j = 1:matchObj.dimquads
    refIndex = find(refStarIdAll(finalRefOrder(1:nRefImage)) == matchObj.star(j), 1);
    if ~isempty(refIndex)
        testIndex = matchObj.field(j);
        fitTheta(testIndex) = refIndex;
        fitOdds(testIndex) = Inf;
    end
end

matchObj.theta = fitTheta;
matchObj.matchodds = fitOdds;
matchObj.refxyz = verifyState.refXyzAll(finalRefOrder, :);
matchObj.refxy = verifyState.refXyAll(finalRefOrder, :);
matchObj.refstarid = refStarIdAll(finalRefOrder);
matchObj.testperm = [verifyState.testGoodIds; excludedFieldIds];

% matchobj_compute_derived
matchObj.objsTried = max(matchObj.field);
matchObj.scale = tanPixelScale(matchObj.wcs);
matchObj.radius = degToDist(matchObj.radiusDeg);
matchObj.nbest = nMatch + nDistractor + nConflict;

end

% =========================================================================
function matchObj = setNullMo(matchObj)
% setNullMo  Mark a match as having nothing to verify (logodds -Inf).
%   Port of set_null_mo (solver/verify.c).
matchObj.nfield = 0;
matchObj.nmatch = 0;
matchObj.objsTried = max(matchObj.field);
matchObj.scale = tanPixelScale(matchObj.wcs);
matchObj.radius = degToDist(matchObj.radiusDeg);
matchObj.nbest = 0;
matchObj.logodds = -Inf;
end

function distance = degToDist(deg)
% degToDist  Chord length of an angle in degrees.
%   Port of deg2dist (include/astrometry/starutil.inc).
distance = sqrt(2*(1 - cos(deg2rad(deg))));
end

% =========================================================================
function verifyState = retrieveIndexStarsForVerify(indexHandle, matchObj, matchAstrometrySort)
% retrieveIndexStarsForVerify  The index stars in the image, by sweep.
%   verifyState = retrieveIndexStarsForVerify(indexHandle, matchObj,
%   matchAstrometrySort) fetches the index stars within the match's
%   radius (or takes matchObj.prefetchedStars), projects them into the
%   image through matchObj.sip if given, else matchObj.wcs, keeps those
%   inside the image of that WCS, and sorts them by sweep number. It
%   returns the verify state with every field present (placeholders for
%   the ones filled in later), as a copy of a persistent template: about
%   3 us per call, against 14 us for a struct(...) literal.
%
%   Port of verify_hit's inline index-star code (solver/verify.c), with
%   its "v->wcs = sip ? sip : sip_wrap_tan(...)" choice.

persistent template
if isempty(template)
    template = struct("refXyzAll", [], "refXyAll", [], "refStarIdAll", [], ...
        "refGoodIds", [], "nRefAll", 0, "nRefImage", 0, "nRef", 0, ...
        "testGoodIds", zeros(0, 1), "testSigma2", zeros(0, 1), "quadCenter", zeros(1, 2), ...
        "quadR2", 0, "dedupExcludedIds", zeros(0, 1), "rorRemovedRef", zeros(0, 1));
end

% The index stars within the match's radius of its center.
if isempty(matchObj.prefetchedStars)
    queryResult = queryIndexStars(indexHandle, matchObj.center, matchObj.radius^2);
else
    queryResult = matchObj.prefetchedStars;
end
nRefAll = numel(queryResult.starID);
refXyzAll = queryResult.starXYZ;
refStarIdAll = queryResult.starID;
refGoodIds = zeros(0, 1);
nRefImage = 0;
refXyAll = zeros(0, 2);

if nRefAll > 0
    % sip_xyzarr2pixelxy goes through RA,Dec (xyzarr2radecdeg, then
    % sip_radec2pixelxy), which normalizes the index's slightly non-unit
    % vectors; near a pole asin(z) magnifies that by 1/cos(Dec), so the
    % projection uses the same round trip.
    [refRa, refDec] = xyzToRadec(refXyzAll);
    projectXyz = radecToXyz(refRa, refDec);
    verifySip = matchObj.sip;
    if isempty(verifySip)
        [pixelXY, ok] = projectXyzToPixelTan(projectXyz, matchObj.wcs);
        imageW = matchObj.wcs.imagew;
        imageH = matchObj.wcs.imageh;
    else
        [pixelXY, ok] = projectXyzToPixelTan(projectXyz, verifySip.wcstan);
        [pixelXY(:, 1), pixelXY(:, 2)] = removeSipDistortion(verifySip, pixelXY(:, 1), pixelXY(:, 2));
        imageW = verifySip.wcstan.imagew;
        imageH = verifySip.wcstan.imageh;
    end
    % Keep those inside the image (sip_pixel_is_inside_image).
    insideImage = ok & pixelXY(:, 1) >= 1 & pixelXY(:, 1) <= imageW & ...
        pixelXY(:, 2) >= 1 & pixelXY(:, 2) <= imageH;
    refXyAll = pixelXY;

    refGoodIds = find(insideImage);
    nRefImage = numel(refGoodIds);
end

if nRefImage > 0
    % Sort by sweep number, as permuted_sort with compare_ints_asc does.
    % Sweep numbers tie often, so the tie order matters. With
    % matchAstrometrySort, astrometrySortOrder gives astrometry.net 0.97's
    % order (its bundled FreeBSD qsort_r); otherwise MATLAB's stable sort
    % gives glibc's. Sorting sweep(refGoodIds) is the same as permuted_sort
    % over refperm, since the sort only compares the keys.
    sweepNumbers = queryResult.sweep(refGoodIds);
    if matchAstrometrySort
        order = astrometrySortOrder(sweepNumbers, "ascend");
    else
        [~, order] = sort(sweepNumbers, "ascend");
    end
    refGoodIds = refGoodIds(order);
end

verifyState = template;
verifyState.refXyzAll = refXyzAll;
verifyState.refXyAll = refXyAll;
verifyState.refStarIdAll = refStarIdAll;
verifyState.refGoodIds = refGoodIds;
verifyState.nRefAll = nRefAll;
verifyState.nRefImage = nRefImage;

end

% =========================================================================
function testGoodIds = verifyGetTestStars(matchObj, dedupExcludedIds, nStars)
% verifyGetTestStars  The field stars to score.
%   testGoodIds = verifyGetTestStars(matchObj, dedupExcludedIds, nStars)
%   is every field star except the duplicates (from
%   computeFieldDedupExclusions, empty without VerifyDedup) and the
%   quad's own stars.
%
%   Port of verify_get_test_stars (solver/verify.c).
keepers = true(nStars, 1);
keepers(dedupExcludedIds) = false;
keepers(matchObj.field) = false;
testGoodIds = find(keepers);

end

% =========================================================================
function [verifyState, effectiveArea, uniformizeCache] = verifyApplyRor(verifyState, matchObj, field, ...
    searchParams, indexInfo, uniformizeCache)
% verifyApplyRor  Uniformize the field stars and keep the relevant stars.
%   [verifyState, effectiveArea, uniformizeCache] = verifyApplyRor(
%   verifyState, matchObj, field, searchParams, indexInfo,
%   uniformizeCache) sets verifyState's testGoodIds, refGoodIds,
%   rorRemovedRef and nRef, and returns the area the kept field stars
%   cover.
%
%   Port of verify_apply_ror (solver/verify.c). Its dedup radii come
%   from the caller (computeFieldDedupExclusions), so testSigma2 is not
%   used here.

fieldXY = field.xy;
fieldW = field.width;
fieldH = field.height;
refGoodIds = verifyState.refGoodIds;
refXyAll = verifyState.refXyAll;
quadCenter = verifyState.quadCenter;
dedupExcludedIds = verifyState.dedupExcludedIds;
indexCutNSide = indexInfo.cutnside;

testGoodIds = verifyGetTestStars(matchObj, dedupExcludedIds, size(fieldXY, 1));

nBinsWide = 0;
nBinsHigh = 0;
binIds = [];
% Uniformize the field stars over a grid of bins about the size of the
% index's healpix cut, if that gives more than one bin.
if field.doUniformize
    [nBinsWide, nBinsHigh] = verifyGetUniformizeScale(indexCutNSide, matchObj.scale, fieldW, fieldH);
    if nBinsWide > 1 || nBinsHigh > 1
        % The grouping of all the field stars by bin is cached across
        % matches (computeFieldUniformizeBins); verifyUniformizeField
        % removes the few stars this match excludes.
        excludedIds = [dedupExcludedIds; matchObj.field(:)];
        [paddedBins, binCounts, binOfStar, uniformizeCache] = computeFieldUniformizeBins( ...
            uniformizeCache, fieldXY, fieldW, fieldH, nBinsWide, nBinsHigh);
        [testGoodIds, binIds] = verifyUniformizeField(testGoodIds, paddedBins, binCounts, ...
            binOfStar, excludedIds, nBinsWide, nBinsHigh);
    end
end

% Without the radius of relevance, the whole field counts.
nRefBeforeRor = numel(refGoodIds);
effectiveArea = fieldW*fieldH;
rorRemovedRef = zeros(0, 1);

% Keep the stars within the radius of relevance of the quad center; the
% effective area is the field's share of bins whose centers are within it.
if field.doRor
    ror2 = computeRelevanceRadius2(verifyState.quadR2, fieldW*fieldH, searchParams.distractorRatio, ...
        nRefBeforeRor, matchObj.pix2);

    % The C code has a per-bin goodbins array only if the field stars
    % were uniformized (binIds non-empty); then both field and index
    % stars are kept by bin. Otherwise the bins are still counted, for
    % effectiveArea, but both lists are kept by distance from the quad
    % center: verify_apply_ror tests "if (goodbins)" again for the index
    % stars, and it is still NULL.
    haveBinIds = ~isempty(binIds);
    if haveBinIds
        binCenters = uniformizeBinCenters(fieldW, fieldH, nBinsWide, nBinsHigh);
        goodBins = sum((binCenters - quadCenter).^2, 2) < ror2;
        keepTest = goodBins(binIds+1);
        testGoodIds = testGoodIds(keepTest);
        nGoodBins = sum(goodBins);
    else
        testR2 = sum((fieldXY(testGoodIds, :) - quadCenter).^2, 2);
        testGoodIds = testGoodIds(testR2 < ror2);
        if nBinsWide == 0
            [nBinsWide, nBinsHigh] = verifyGetUniformizeScale(indexCutNSide, matchObj.scale, fieldW, fieldH);
        end
        binCenters = uniformizeBinCenters(fieldW, fieldH, nBinsWide, nBinsHigh);
        nGoodBins = sum(sum((binCenters - quadCenter).^2, 2) < ror2);
    end
    effectiveArea = fieldW*fieldH*(nGoodBins/(nBinsWide*nBinsHigh));

    if haveBinIds
        refBin = computeXyBinIds(refXyAll(refGoodIds, :), fieldW, fieldH, nBinsWide, nBinsHigh);
        keepRef = goodBins(refBin+1);
    else
        refR2 = sum((refXyAll(refGoodIds, :) - quadCenter).^2, 2);
        keepRef = refR2 < ror2;
    end
    rorRemovedRef = refGoodIds(~keepRef);
    refGoodIds = refGoodIds(keepRef);
end

verifyState.testGoodIds = testGoodIds;
verifyState.refGoodIds = refGoodIds;
verifyState.rorRemovedRef = rorRemovedRef;
verifyState.nRef = numel(refGoodIds);

end

function [nBinsWide, nBinsHigh] = verifyGetUniformizeScale(cutNSide, pixelScale, W, H)
% verifyGetUniformizeScale  Grid size for uniformizing the field stars.
%   [nBinsWide, nBinsHigh] = verifyGetUniformizeScale(cutNSide,
%   pixelScale, W, H): bins about the size of the healpix tiles the
%   index's stars were cut by (cutNSide), at least 1 each way.
%
%   Port of verify_get_uniformize_scale (solver/verify.c).
arcsecPerArcmin = 60;
cutArcsec = healpixSideLengthArcmin(cutNSide)*arcsecPerArcmin;
cutPix = cutArcsec/pixelScale;
nBinsWide = max(1, round(W/cutPix));
nBinsHigh = max(1, round(H/cutPix));
end

function arcmin = healpixSideLengthArcmin(nSide)
% healpixSideLengthArcmin  Side length of a healpix tile, in arcminutes.
%   Port of healpix_side_length_arcmin (util/healpix.c).
arcminPerRad = 180*60/pi;
nBasePixels = 12;
arcmin = sqrt((4*pi*arcminPerRad^2)/(nBasePixels*nSide^2));
end

function [newOrder, binIds] = verifyUniformizeField(starIds, paddedBins, binCounts, binOfStar, excludedIds, ...
    nBinsWide, nBinsHigh)
% verifyUniformizeField  Reorder the field stars round-robin by bin.
%   [newOrder, binIds] = verifyUniformizeField(starIds, paddedBins,
%   binCounts, binOfStar, excludedIds, nBinsWide, nBinsHigh) takes one
%   star from each bin per round, keeping each bin's order (brightest
%   first), and returns the stars in that order with the 0-based bin of
%   each. The grouping comes from computeFieldUniformizeBins' cache; the
%   stars in excludedIds (the duplicates and the quad's stars) are
%   removed from it first, by shifting the rest of each bin's column up.
%   A star listed twice in excludedIds is removed once. The result is
%   the same as grouping starIds from scratch, since a star's bin
%   depends only on its position.
%
%   Port of verify_uniformize_field (solver/verify.c).
% Remove the excluded stars from the cached bins.
for excludedNo = 1:numel(excludedIds)
    starId = excludedIds(excludedNo);
    bin = binOfStar(starId) + 1;
    binCount = binCounts(bin);
    pos = find(paddedBins(1:binCount, bin) == starId, 1);
    if ~isempty(pos)
        paddedBins(pos:binCount-1, bin) = paddedBins(pos+1:binCount, bin);
        binCounts(bin) = binCount - 1;
    end
end

% Round-robin: each round takes the next star of every bin, in bin order.
nStars = numel(starIds);
newOrder = zeros(nStars, 1);
binIds = zeros(nStars, 1);
nPlaced = 0;
roundNo = 0;
while nPlaced < nStars
    for j = 0:nBinsHigh-1
        for i = 0:nBinsWide-1
            bin = j*nBinsWide + i + 1;
            if roundNo < binCounts(bin)
                nPlaced = nPlaced + 1;
                newOrder(nPlaced) = paddedBins(roundNo+1, bin);
                binIds(nPlaced) = bin - 1;
            end
        end
    end
    roundNo = roundNo + 1;
end
end

function binCenters = uniformizeBinCenters(fieldW, fieldH, nBinsWide, nBinsHigh)
% uniformizeBinCenters  Center of each grid bin, in pixels.
%   binCenters = uniformizeBinCenters(fieldW, fieldH, nBinsWide,
%   nBinsHigh) has row b+1 for 0-based bin b.
%
%   Port of verify_uniformize_bin_centers (solver/verify.c).
binCenters = zeros(nBinsWide*nBinsHigh, 2);
for j = 0:nBinsHigh-1
    for i = 0:nBinsWide-1
        bin = j*nBinsWide + i + 1;
        binCenters(bin, 1) = (i + 0.5)*fieldW/nBinsWide;
        binCenters(bin, 2) = (j + 0.5)*fieldH/nBinsHigh;
    end
end
end

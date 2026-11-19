function state = runQuadSearch(field, indexBatch, searchParams, depthRange, state)
% runQuadSearch  Search one index batch over one depth range of stars.
%
%   state = runQuadSearch(field, indexBatch, searchParams, depthRange,
%   state) tries every quad the field stars in depthRange can form
%   against the indexes of indexBatch, in the C solver's order, and
%   stops as soon as one solves the field. For each new star
%   ("newpoint"), from the first of depthRange to the last:
%     - Branch 1: quads whose backbone ends at the new star (A, new):
%       for each index, then each A.
%     - Branch 2: quads that use the new star as an extra star: for each
%       backbone (A, B) of earlier stars, then each index.
%   The order matters, since it decides which quad solves first, so it
%   follows solver_run exactly; the per-pair geometry (checkQuadScale,
%   checkQuadInbox) does not depend on the index and is computed once
%   per pair.
%
%   Each newpoint is done in four phases:
%     1. List the code lookups of both branches, in order.
%     2. Look up all of them, one batched k-d tree search per index
%        (single searches below 100 lookups).
%     3. For every hit, get its index stars, apply the RA/Dec and scale
%        checks, and fit a TAN WCS with its field center and radius
%        (fitTanWcsBatch).
%     4. Replay the fitted hits in order through handleQuadHit, with the
%        counters set as the one-at-a-time C loop would have them.
%   Phases 1 to 3 only read the field, the indexes and the settings, so
%   doing them early changes no result; only the work after a solving
%   hit in its own newpoint is wasted.
%
%   A code cache saves rebuilding the same candidate quads and codes for
%   every index of a depth range (without InParallel, solverEngine calls
%   this once per index): a quad's candidates and codes depend only on
%   the field stars, the parity and the code tolerance, and its kept
%   permutations only on the index's CXDX and CXDXLT1 flags. The cache
%   is kept in state for the depth range; it changes no result.
%
%   Input Arguments
%     field - The field
%       struct from preprocessField, as solverEngine completes it (uses
%       x, y, xy, width, height and firstPass)
%     indexBatch - The indexes to search
%       one element of solverEngine's index batches, with fields
%       fileNames, minAB2, maxAB2, quadStars, cxLessThanDx,
%       meanXBelowHalf, aggregateMinAB2, aggregateMaxAB2 and indexInfo
%     searchParams - Search settings
%       struct from solverEngine (code tolerance, parity, scale bounds,
%       verifyPix, distractorRatio, the log-odds thresholds, tweak
%       orders and the RA/Dec restriction useRadec, centerXyz and
%       searchR2)
%     depthRange - Stars to add as new stars
%       [first last], 1-based and inclusive, last at most the number of
%       field stars and 1000
%     state - The search state
%       struct carried across calls, with these fields:
%       indexHandles     Handle of each index of the batch, 0 if not
%                        open. An index is opened when its first quad
%                        is tried, so an index never tried is never
%                        read.
%       solved, mo       Whether the field is solved, and the solution.
%                        If solved is true on entry, nothing is done.
%       solvedIndexNo    Position in the batch of the solving index.
%       numtries, nummatches, numscaleok, nVerified
%                        The C solver's counters, written into each
%                        match (quads tried, matched, of good scale,
%                        verified).
%       bestLogOdds      Largest first-verification log-odds so far.
%       bestMatch        Best kept match, for ConsoleOutput.
%       cpuStartTime     cputime at the start of the run, for each
%                        match's timeUsed.
%       dedupCache, uniformizeCache
%                        The caches of computeFieldDedupExclusions and
%                        computeFieldUniformizeBins, kept for the whole
%                        solve.
%       codeCacheRange, codeCacheB1, codeCacheB2
%                        The code cache and the depth range it is for.
%
%   Output Arguments
%     state - The search state, updated
%       struct
%
%   Algorithm
%     Section 1.3 of PlateSolvingAlgorithm.md, the loop structure,
%     with Part 3 (quad building) and section 4.5 (range search).
%
%   Porting Notes
%     Port of solver_run, try_all_codes, try_permutations and
%     resolve_matches (solver/solver.c). The C code looks up and
%     verifies one code at a time; batching the lookups and fits per
%     newpoint gives identical results much faster. solver_run's
%     "priming" of the pairs below the first star is not needed, since
%     branch 2 rebuilds each pair's data for every newpoint. MaxQuads
%     and MaxMatches (no solveField option) are not ported.
%
%   See also solverEngine, handleQuadHit, kdtreeRangeSearchBatch,
%   fitTanWcsBatch.

indexHandles = state.indexHandles;
if state.solved
    return;
end

startStar = depthRange(1);
numStars = depthRange(2);
nIndex = numel(indexHandles);
% Read once into locals for the loops below.
fieldX = field.x;
fieldY = field.y;
parity = searchParams.parity;
codeTolerance = searchParams.codeTolerance;
indexFileNames = indexBatch.fileNames;
indexMinAB2 = indexBatch.minAB2;
indexMaxAB2 = indexBatch.maxAB2;
indexQuadStars = indexBatch.quadStars;
aggregateMinAB2 = indexBatch.aggregateMinAB2;
aggregateMaxAB2 = indexBatch.aggregateMaxAB2;
% This run's CPU-time base (solverEngine's resetSolverCounters), for
% handleQuadHit's mo.timeUsed: the one per-run value in this function's
% own copy of searchParams.
searchParams.cpuStartTime = state.cpuStartTime;

% Each index's code-lookup arrays (indexCommand 'codeTree'), fetched the
% first time the index is tried in this call -- see processNewpoint.
codeTrees = cell(nIndex, 1);

% Code cache (see the help above): each candidate set's row count, code
% variants and, per CXDX/CXDXLT1 flag pair, kept permutations, for the
% whole depth range. The lookups are still made per index, in the same
% order. Slot = newpoint - startStar + 1; branch 1 entries are keyed by
% A, branch 2 entries by (Ap, Bp). An entry built for another dimquad is
% rebuilt.
nSlots = numStars - startStar + 1;
if isequal(state.codeCacheRange, [startStar, numStars])
    asBCache = state.codeCacheB1;
    asCCache = state.codeCacheB2;
else
    asBCache = cell(nSlots, 1);
    asCCache = cell(nSlots, 1);
end

% Each newpoint is done in the four phases of the help above. Phase 1 is
% the two branch loops below: each candidate set only records its
% lookups (a segment: index, kept permutations, row count), in order.
% processNewpoint does phases 2 to 4.
for newpoint = startStar:numStars
    slot = newpoint - startStar + 1;
    if isempty(asBCache{slot})
        asBCache{slot} = cell(max(newpoint - 1, 1), 1);
        asCCache{slot} = cell(max(newpoint - 1, 1), max(newpoint - 1, 1));
    end
    % Phase 1's record: one segment per (candidate set, index).
    nSegments = 0;
    segIndexId = zeros(64, 1);
    segRows = zeros(64, 1);
    segPerms = cell(64, 1);
    % --- Branch 1: quads with the new star ("B") on the diagonal ---------
    % The C order: index outer, A inner.
    B = newpoint;
    if B >= 2
        candidatesForB = (1:B)';
        candidatesForB(candidatesForB == B) = [];

        % The (A,B) geometry does not depend on the index (get_tolerance
        % is always codetol^2), so it is computed once per A here, outside
        % the index loop; inside it, it would be repeated for every index.
        pairInfoByA = cell(B - 1, 1);
        eligibleByA = cell(B - 1, 1);
        for A = 1:(B - 1)
            pairInfo = checkQuadScale(fieldX, fieldY, A, B, aggregateMinAB2, aggregateMaxAB2);
            pairInfoByA{A} = pairInfo;
            % The stars that can complete a quad with backbone (A, B).
            if pairInfo.scaleOk
                candidates = candidatesForB(candidatesForB ~= A);
                [eligible, ~] = checkQuadInbox(fieldX, fieldY, pairInfo, candidates, codeTolerance);
                eligibleByA{A} = candidates(eligible);
            end
        end

        % Per index and A: the backbone must also fit the index's own size
        % range; then the candidate quads (cached, or built), the index
        % opened the first time it has a quad to try, and the lookups
        % recorded as a segment.
        for indexNo = 1:nIndex
            starsPerQuad = indexQuadStars(indexNo);
            for A = 1:(B - 1)
                pairInfo = pairInfoByA{A};
                if ~pairInfo.scaleOk
                    continue;
                end
                if pairInfo.scale < indexMinAB2(indexNo) || pairInfo.scale > indexMaxAB2(indexNo)
                    continue;
                end
                entry = asBCache{slot}{A};
                if isempty(entry) || entry.dimquad ~= starsPerQuad
                    eligibleStars = eligibleByA{A};
                    quadCandidates = selectQuadCandidates(A, B, eligibleStars, starsPerQuad - 2);
                    entry = newCodeEntry(quadCandidates, starsPerQuad, fieldX, fieldY, parity);
                end
                if indexHandles(indexNo) == 0 && entry.nRows > 0
                    indexHandles(indexNo) = openIndexHandle(char(indexFileNames(indexNo)));
                    state.indexHandles = indexHandles;
                end
                if entry.nRows > 0 && isempty(codeTrees{indexNo})
                    codeTrees{indexNo} = indexCommand("codeTree", indexHandles(indexNo));
                end
                [entry, permSet] = permSurvivors(entry, indexNo, codeTrees{indexNo}, indexBatch, codeTolerance);
                asBCache{slot}{A} = entry;
                nSegments = nSegments + 1;
                segIndexId(nSegments) = indexNo;
                segRows(nSegments) = entry.nRows;
                segPerms{nSegments} = permSet;
            end
        end
    end

    % --- Branch 2: quads with the new star ("C") off the diagonal --------
    % The C order: (A,B) pair outer, index inner, with A the outer pair
    % loop and B > A the inner one. Looping B outer reorders the hits when
    % two pairs with the same newpoint both match, and can solve on a
    % different quad than solve-field.
    C = newpoint;
    for Ap = 1:(newpoint - 1)
        for Bp = (Ap + 1):(newpoint - 1)
            % The new star must be one of the stars that can complete the
            % backbone (Ap, Bp); the other extras come from the rest.
            pairInfo = checkQuadScale(fieldX, fieldY, Ap, Bp, aggregateMinAB2, aggregateMaxAB2);
            if ~pairInfo.scaleOk
                continue;
            end
            candidatesFull = (1:newpoint)';
            candidatesFull(candidatesFull == Ap | candidatesFull == Bp) = [];
            [eligible, ~] = checkQuadInbox(fieldX, fieldY, pairInfo, candidatesFull, codeTolerance);
            eligibleStars = candidatesFull(eligible);
            if ~any(eligibleStars == C)
                continue; % "C is not in the box for A,B", as in C
            end
            extrasPool = eligibleStars(eligibleStars ~= C);
            for indexNo = 1:nIndex
                starsPerQuad = indexQuadStars(indexNo);
                if pairInfo.scale < indexMinAB2(indexNo) || pairInfo.scale > indexMaxAB2(indexNo)
                    continue;
                end
                entry = asCCache{slot}{Ap, Bp};
                if isempty(entry) || entry.dimquad ~= starsPerQuad
                    % C takes the first extra slot: starsPerQuad - 3 more.
                    combos = safeNchoosek(extrasPool, starsPerQuad-3);
                    quadCandidates = [repmat([Ap, Bp, C], size(combos, 1), 1), combos];
                    entry = newCodeEntry(quadCandidates, starsPerQuad, fieldX, fieldY, parity);
                end
                if indexHandles(indexNo) == 0 && entry.nRows > 0
                    indexHandles(indexNo) = openIndexHandle(char(indexFileNames(indexNo)));
                    state.indexHandles = indexHandles;
                end
                if entry.nRows > 0 && isempty(codeTrees{indexNo})
                    codeTrees{indexNo} = indexCommand("codeTree", indexHandles(indexNo));
                end
                [entry, permSet] = permSurvivors(entry, indexNo, codeTrees{indexNo}, indexBatch, codeTolerance);
                asCCache{slot}{Ap, Bp} = entry;
                nSegments = nSegments + 1;
                segIndexId(nSegments) = indexNo;
                segRows(nSegments) = entry.nRows;
                segPerms{nSegments} = permSet;
            end
        end
    end

    % Phases 2 to 4 for this newpoint.
    segments = struct("indexId", segIndexId(1:nSegments), "rows", segRows(1:nSegments), ...
        "perms", {segPerms(1:nSegments)});
    [state, stopped] = processNewpoint(segments, codeTrees, field, indexBatch, searchParams, state);
    if stopped
        return;
    end
end

% Keep the code cache for the next call over this depth range.
state.codeCacheRange = [startStar, numStars];
state.codeCacheB1 = asBCache;
state.codeCacheB2 = asCCache;
end

% =========================================================================
function entry = newCodeEntry(quadCandidates, starsPerQuad, fieldX, fieldY, parity)
% newCodeEntry  A code-cache entry for a set of candidate quads.
%   entry = newCodeEntry(quadCandidates, starsPerQuad, fieldX, fieldY,
%   parity) holds the set's row count, dimquad and code variants in the
%   C order: by quad row, then parity outer and backbone inner, as
%   try_all_codes tries them (a stable sort of computeQuadCode's blocks
%   by row). permSurvivors adds the kept permutations for each index
%   flag pair to entry.perm when the pair is first used.
entry.dimquad = starsPerQuad;
entry.nRows = size(quadCandidates, 1);
entry.perm = cell(2, 2);
if entry.nRows == 0
    return;
end
codes = computeQuadCode(fieldX, fieldY, quadCandidates, starsPerQuad, parity);
[entry.variantRow, variantOrder] = sort(codes.quadRow);
entry.variants.quadRow = (1:numel(variantOrder))';
entry.variants.stars = codes.stars(variantOrder, :);
entry.variants.code = codes.code(variantOrder, :);
entry.variants.parityFlipped = codes.parityFlipped(variantOrder);
entry.variants.backboneSwapped = codes.backboneSwapped(variantOrder);
end

% =========================================================================
function combos = safeNchoosek(pool, k)
% safeNchoosek  nchoosek(pool, k), with no rows if pool is too small.
%   combos = safeNchoosek(pool, k) returns zero rows when numel(pool) < k
%   (where nchoosek raises an error), as add_stars produces none, and one
%   empty row for k = 0.
if k == 0
    combos = zeros(1, 0);
elseif numel(pool) < k
    combos = zeros(0, k);
else
    combos = nchoosek(pool, k);
end
end

% =========================================================================
function [entry, permSet] = permSurvivors(entry, indexNo, tree, indexBatch, codeTolerance)
% permSurvivors  The code lookups of a candidate set, for one index.
%   [entry, permSet] = permSurvivors(entry, indexNo, tree, indexBatch,
%   codeTolerance) returns the kept permutations for the index's
%   CXDX/CXDXLT1 flags (cached in entry.perm): permSet.code,
%   permSet.stars and permSet.parityFlipped, one row per lookup, and
%   permSet.row, each lookup's 1-based row in the set. permSet is [] for
%   an empty set. The two stable sorts (newCodeEntry's and the one
%   below) give the C order: row, then variant (parity outer, backbone
%   inner), then permutation.
permSet = [];
if entry.nRows == 0
    return;
end
cxSlot = indexBatch.cxLessThanDx(indexNo) + 1;
meanSlot = indexBatch.meanXBelowHalf(indexNo) + 1;
permSet = entry.perm{cxSlot, meanSlot};
if isempty(permSet)
    survivors = permuteQuadCode(entry.variants, indexBatch.cxLessThanDx(indexNo), ...
        indexBatch.meanXBelowHalf(indexNo), codeTolerance);
    % permuteQuadCode returns permutation-major blocks; a stable sort by
    % variant position gives variant-major order, permutations in order.
    [survivorVariant, survivorOrder] = sort(survivors.quadRow);
    permSet.code = survivors.code(survivorOrder, :);
    permSet.stars = survivors.stars(survivorOrder, :);
    permSet.parityFlipped = survivors.parityFlipped(survivorOrder);
    permSet.row = entry.variantRow(survivorVariant);
    entry.perm{cxSlot, meanSlot} = permSet;
end
if size(permSet.code, 2) ~= tree.codeD
    error("runQuadSearch:codeLength", ...
        "Codes have %d elements, but index %d's code tree has %d dimensions.", ...
        size(permSet.code, 2), indexNo, tree.codeD);
end
end

% =========================================================================
function [state, stopped] = processNewpoint(segments, codeTrees, field, indexBatch, searchParams, state)
% processNewpoint  Phases 2 to 4 of one newpoint.
%   [state, stopped] = processNewpoint(segments, codeTrees, field,
%   indexBatch, searchParams, state) looks up, fits and verifies the
%   codes phase 1 listed. Segment s is one candidate set: index
%   segments.indexId(s), segments.rows(s) candidate rows and kept
%   permutations segments.perms{s}. codeTrees holds the batch's code
%   trees, by index. Lookup g is the g-th code lookup of the newpoint in
%   the C order; hit h the h-th k-d tree hit, also in order (by lookup,
%   then in kdtreeRangeSearch's order). stopped is true if a hit solved
%   the field.
%
%   During the replay the counters are what the one-at-a-time loop had
%   at hit h of lookup g: numtries is the segment's start plus the
%   lookup's row (try_all_codes counts per row), nummatches the start
%   plus h (resolve_matches counts every hit), and numscaleok the start
%   plus the fitted hits up to h. After the newpoint all three equal
%   what the loop left.
lookupBatchMin = 100; % batched lookups are slower below about 100
segIndexId = segments.indexId;
segRows = segments.rows;
segPerms = segments.perms;
indexHandles = state.indexHandles;

stopped = false;
nSegments = numel(segIndexId);
% Each segment's number of lookups (its kept permutations).
nLookups = zeros(nSegments, 1);
for seg = 1:nSegments
    if ~isempty(segPerms{seg})
        nLookups(seg) = numel(segPerms{seg}.row);
    end
end
numTriesStart = state.numtries;
numTriesEnd = numTriesStart + sum(segRows);
nTotal = sum(nLookups);
if nTotal == 0
    state.numtries = numTriesEnd;
    return;
end
% numtries at the start of each segment, and each lookup's segment and row.
segBase = numTriesStart + [0; cumsum(segRows(1:end-1))];
% reshape: repelem of a scalar (one segment) returns a row, keep columns
lookupSeg = reshape(repelem((1:nSegments)', nLookups), [], 1);
lookupRow = (1:nTotal)' - reshape(repelem(cumsum(nLookups) - nLookups, nLookups), [], 1); % row in its segment's permSet
lookupIndexNo = segIndexId(lookupSeg);
indexList = unique(lookupIndexNo)';

% --- Phase 2: code lookups, per index -----------------------------------
maxDist2 = searchParams.codeTolerance^2; % get_tolerance: codetol^2
hitLookupCells = cell(numel(indexList), 1);
hitIdCells = cell(numel(indexList), 1);
hitDistCells = cell(numel(indexList), 1);
lookupPos = zeros(nTotal, 1); % lookup g's row in its index's lookup list
starsByIndex = cell(max(indexList), 1);
% Each index's codes are looked up together (batched from lookupBatchMin
% lookups up), and each hit keeps the number of its lookup.
for listNo = 1:numel(indexList)
    indexNo = indexList(listNo);
    lookups = find(lookupIndexNo == indexNo);
    lookupPos(lookups) = 1:numel(lookups);
    indexSegs = find(segIndexId == indexNo & nLookups > 0);
    tree = codeTrees{indexNo};
    codes = cell(numel(indexSegs), 1);
    stars = cell(numel(indexSegs), 1);
    for s = 1:numel(indexSegs)
        permSet = segPerms{indexSegs(s)};
        codes{s} = permSet.code;
        stars{s} = permSet.stars;
    end
    queries = vertcat(zeros(0, tree.codeD), codes{:});
    starsByIndex{indexNo} = vertcat(stars{:});
    if numel(lookups) >= lookupBatchMin
        [hitIds, hitDist2, hitQuery] = kdtreeRangeSearchBatch(tree, queries, maxDist2);
    else
        idCells = cell(numel(lookups), 1);
        distCells = cell(numel(lookups), 1);
        hitCounts = zeros(numel(lookups), 1);
        for k = 1:numel(lookups)
            [idCells{k}, distCells{k}] = kdtreeRangeSearch(tree, queries(k, :), maxDist2);
            hitCounts(k) = numel(idCells{k});
        end
        hitQuery = reshape(repelem((1:numel(lookups))', hitCounts), [], 1);
        hitIds = vertcat(zeros(0, 1), idCells{:});
        hitDist2 = vertcat(zeros(0, 1), distCells{:});
    end
    hitLookupCells{listNo} = lookups(hitQuery);
    hitIdCells{listNo} = hitIds;
    hitDistCells{listNo} = hitDist2;
end
hitLookup = vertcat(zeros(0, 1), hitLookupCells{:});
hitId = vertcat(zeros(0, 1), hitIdCells{:});
hitDist2 = vertcat(zeros(0, 1), hitDistCells{:});
% The hits of several indexes back into lookup order.
if numel(indexList) > 1
    [hitLookup, order] = sort(hitLookup); % stable: keeps each lookup's own hit order
    hitId = hitId(order);
    hitDist2 = hitDist2(order);
end
nHits = numel(hitLookup);
numMatchesStart = state.nummatches;
numScaleOkStart = state.numscaleok;
if nHits == 0
    state.numtries = numTriesEnd;
    return;
end
% Each lookup's run of hits.
hitCount = accumarray(hitLookup, 1, [nTotal, 1]);
hitStart = cumsum(hitCount) - hitCount + 1;

% --- Phase 3: quad stars, cheap rejections, fit and center, per index ----
hitFit = zeros(nHits, 1); % hit h's column in fitsByIndex{its index}, or 0
fitsByIndex = cell(max(indexList), 1);
arcsecPerDeg = 3600; % also for matchObj.scale, phase 4
for indexNo = indexList
    indexHits = find(lookupIndexNo(hitLookup) == indexNo);
    if isempty(indexHits)
        continue;
    end
    tree = codeTrees{indexNo};
    stars = starsByIndex{indexNo}(lookupPos(hitLookup(indexHits)), :); % each hit's field quad
    starsPerQuad = size(stars, 2);
    nIndexHits = numel(indexHits);
    % Each hit's index quad: its star IDs and their unit vectors.
    matchStarIds = indexRows(tree.quads, hitId(indexHits)+1);
    matchStarXYZ = indexRows(tree.starsXYZ, reshape(matchStarIds.', [], 1)+1);
    quadFieldX = field.x(stars);
    quadFieldY = field.y(stars);
    if nIndexHits == 1 % field.x(stars) of a 1xD index is 1xD already; keep nIndexHits x D
        quadFieldX = reshape(quadFieldX, 1, starsPerQuad);
        quadFieldY = reshape(quadFieldY, 1, starsPerQuad);
    end

    % The two cheap rejections of resolve_matches: the RA/Dec restriction
    % ("outofbounds") and the scale of the A-B backbone. A NaN abScale
    % passes, as in C.
    candOk = true(nIndexHits, 1);
    if searchParams.useRadec
        dist2 = sum((matchStarXYZ - searchParams.centerXyz).^2, 2);
        candOk = ~any(reshape(dist2 > searchParams.searchR2, starsPerQuad, nIndexHits), 1)';
    end
    starA = matchStarXYZ(1:starsPerQuad:end, :);
    starB = matchStarXYZ(2:starsPerQuad:end, :);
    skyDist2 = sum((starA - starB).^2, 2);
    pixelDist2 = (quadFieldX(:, 1) - quadFieldX(:, 2)).^2 + (quadFieldY(:, 1) - quadFieldY(:, 2)).^2;
    angularRad = acos(1 - skyDist2/2);   % distsq2rad
    abScale = angularRad.^2./pixelDist2;
    candOk = candOk & ~(abScale > searchParams.abscaleHigh | abScale < searchParams.abscaleLow);

    % For the survivors: the fit, then the arcsec-per-pixel check, and
    % the field center and radius the first verification's star query
    % needs.
    k = find(candOk);
    if isempty(k)
        continue;
    end
    skyStars = permute(reshape(matchStarXYZ.', 3, starsPerQuad, nIndexHits), [2 1 3]);
    fieldStars = cat(2, reshape(quadFieldX(k, :).', starsPerQuad, 1, []), ...
        reshape(quadFieldY(k, :).', starsPerQuad, 1, []));
    fitResults = fitTanWcsBatch(skyStars(:, :, k), fieldStars, field);
    arcsecPerPix = fitResults.scale*arcsecPerDeg;
    okFit = ~(arcsecPerPix > searchParams.funitsUpper | arcsecPerPix < searchParams.funitsLower);
    fitIds = k(okFit);
    if isempty(fitIds)
        continue;
    end
    % The fits that pass, for this index; hitFit points a hit to its fit.
    indexFits.cd = fitResults.cd(:, :, okFit);
    indexFits.crpix = fitResults.crpix(:, okFit);
    indexFits.crval = fitResults.crval(:, okFit);
    indexFits.scale = fitResults.scale(okFit);
    indexFits.center = fitResults.center(:, okFit);
    indexFits.radius = fitResults.radius(okFit);
    indexFits.radiusDeg = fitResults.radiusDeg(okFit);
    indexFits.starIDs = matchStarIds(fitIds, :);
    indexFits.xyz = skyStars(:, :, fitIds);
    fitsByIndex{indexNo} = indexFits;
    hitFit(indexHits(fitIds)) = 1:numel(fitIds);
end

% --- Phase 4: replay the fitted hits in the C order ----------------------
fitted = find(hitFit > 0);
fitRank = cumsum(hitFit > 0); % fitted hits up to and including hit h
fieldXY = field.xy;
fittedLookups = unique(hitLookup(fitted))'; % ascending: the C lookup order
for lookupNo = fittedLookups
    seg = lookupSeg(lookupNo);
    permSet = segPerms{seg};
    k = lookupRow(lookupNo);
    indexNo = segIndexId(seg);
    indexFits = fitsByIndex{indexNo};
    indexInfo = indexBatch.indexInfo(indexNo);
    indexHandle = indexHandles(indexNo);
    indexInfo.handle = indexHandle; % verifyHit's star queries
    quadStars = permSet.stars(k, :);
    starsPerQuad = numel(quadStars);
    quadXY = fieldXY(quadStars, :);
    hitRange = hitStart(lookupNo):(hitStart(lookupNo) + hitCount(lookupNo) - 1);
    fittedHits = hitRange(hitFit(hitRange) > 0); % this lookup's fitted hits, in order
    fitCols = hitFit(fittedHits);

    % The first verification's star queries of this lookup's fitted hits,
    % in one batched k-d tree search; handleQuadHit's tune-up query is
    % never prefetched.
    prefetchedStars = cell(numel(fittedHits), 1);
    if numel(fittedHits) >= 2 % a single hit does its own query
        batchResults = queryIndexStarsBatch(indexHandle, indexFits.center(:, fitCols)', indexFits.radius(fitCols)'.^2);
        for m = 1:numel(fittedHits)
            prefetchedStars{m} = batchResults(m);
        end
    end
    % Every hit of a lookup has the same field quad: its center and each
    % field star's squared distance from it (over quadR2) once per lookup.
    [quadCenter, quadR2] = computeQuadCenter(fieldXY, quadStars);
    quadDist2Ratio = sum((fieldXY - quadCenter).^2, 2)/quadR2;

    for m = 1:numel(fittedHits)
        hit = fittedHits(m);
        col = fitCols(m);
        state.numtries = segBase(seg) + permSet.row(k);
        state.nummatches = numMatchesStart + hit; % solver->nummatches++, every hit
        state.numscaleok = numScaleOkStart + fitRank(hit); % numscaleok++

        % matchObj from the fully shaped template (see moStructTemplate):
        % every assignment overwrites a field.
        matchObj = moStructTemplate();
        % matchObj.wcs comes shaped from the template: setting its three
        % fitted fields is about 3 times faster than a struct(...) per hit.
        matchObj.wcs.crval = indexFits.crval(:, col)';
        matchObj.wcs.crpix = indexFits.crpix(:, col)';
        matchObj.wcs.cd = indexFits.cd(:, :, col);
        matchObj.scale = indexFits.scale(col)*arcsecPerDeg;  % arcsec/pixel, as in C
        matchObj.parity = permSet.parityFlipped(k);
        matchObj.dimquads = starsPerQuad;
        matchObj.field = quadStars;
        matchObj.star = indexFits.starIDs(col, :);
        matchObj.quadpix = quadXY;
        % quadpix_orig equals quadpix here: predistort and pixel_xscale are
        % not ported (see preprocessField).
        matchObj.quadpixOrig = quadXY;
        matchObj.quadxyz = indexFits.xyz(:, :, col);
        matchObj.sip = [];
        matchObj.ids = zeros(1, starsPerQuad); % "matchObj.ids[i] = 0"
        matchObj.quadNo = hitId(hit);
        matchObj.codeErr = hitDist2(hit); % "matchObj.code_err = krez->sdists[jj]"
        matchObj.quadNPeers = hitCount(lookupNo); % "matchObj.quad_npeers = krez->nres"
        matchObj.quadsTried = state.numtries;
        matchObj.quadsMatched = state.nummatches;
        matchObj.quadsScaleOk = state.numscaleok;
        % set_matchobj_template's per-field constants (always these here:
        % one field per .axy, no FIELDID).
        matchObj.fieldNum = 1;
        matchObj.fieldFile = 0;
        matchObj.fieldName = "";
        matchObj.center = indexFits.center(:, col)';
        matchObj.radius = indexFits.radius(col);
        matchObj.radiusDeg = indexFits.radiusDeg(col);
        matchObj.prefetchedStars = prefetchedStars{m}; % first verification only

        % match_distance_in_pixels2, once per hit, from this hit's fitted
        % scale. Every verification of the hit uses it, even after the
        % tune-up changes matchObj.scale, as in C.
        pix2 = searchParams.verifyPix^2 + (indexInfo.jitter/matchObj.scale)^2;
        matchObj.pix2 = pix2;

        % Each field star's duplicate radius: its positional error for this
        % quad (the square root of verifyHit's variance, do_gamma).
        radii = sqrt(pix2*(1 + quadDist2Ratio));
        [dedupExcludedIds, state.dedupCache] = computeFieldDedupExclusions( ...
            state.dedupCache, field, fieldXY, radii);

        % "mo->nverified = sp->num_verified++": a post-increment, so the
        % match gets the count before this one. handleQuadHit verifies
        % every hit it is given.
        matchObj.nVerified = state.nVerified;
        state.nVerified = state.nVerified + 1;

        [matchObj, solved, kept, state.uniformizeCache, firstLogOdds] = handleQuadHit( ...
            indexInfo, matchObj, field, searchParams, dedupExcludedIds, state.uniformizeCache);
        % sp->best_logodds: the largest first-verification log-odds.
        state.bestLogOdds = max(state.bestLogOdds, firstLogOdds);
        % The run's best_match, only printed: the log-odds compared as
        % the C floats they are.
        if kept && searchParams.consoleOutput && (isempty(state.bestMatch) || ...
                single(matchObj.logodds) > single(state.bestMatch.logodds))
            state.bestMatch = matchObj;
            state.bestMatch.theta = []; % taken by record_match_callback
            state.bestMatch.testperm = [];
        end

        % A solving hit ends the search.
        if solved
            state.solved = true;
            state.mo = matchObj;
            state.solvedIndexNo = indexNo;
            stopped = true;
            return;
        end
    end
end
state.numtries = numTriesEnd;
state.nummatches = numMatchesStart + nHits;
state.numscaleok = numScaleOkStart + numel(fitted);
end
% =========================================================================
function rowValues = indexRows(array, rowIds)
% indexRows  Rows of one of an index's per-row arrays.
%   rowValues = indexRows(array, rowIds) reads the 1-based rows rowIds
%   of an in-memory matrix or a LazyIndexArray, as indexCommand's rowsOf
%   does.
if isnumeric(array)
    rowValues = array(rowIds, :);
elseif array.IsLoaded
    rowValues = array.Values(rowIds, :);
else
    rowValues = array.rows(rowIds);
end
end

% =========================================================================
function matchTemplate = moStructTemplate()
% moStructTemplate  An empty MatchObj with every field.
%   matchTemplate = moStructTemplate() returns a placeholder MatchObj,
%   built once and copied on every call, so each hit overwrites fields
%   instead of growing a new struct. It has every field the search,
%   handleQuadHit and verifyHit set, as the C MatchObj has them all;
%   the placeholder values are never read. Its wcs field is a TAN struct
%   in fitTanWcs's field order. prefetchedStars and pix2 are inputs of
%   verifyHit; solverEngine removes them from the solution.
persistent cached
if isempty(cached)
    wcsTemplate = struct("crval", [0 0], "crpix", [0 0], "cd", zeros(2), ...
        "imagew", 0, "imageh", 0, "sin", false);
    cached = struct("wcs", wcsTemplate, "scale", 0, "parity", false, "dimquads", 0, ...
        "field", [], "star", [], "quadpix", [], "quadpixOrig", [], ...
        "quadxyz", [], "sip", [], "ids", [], "quadNo", 0, "codeErr", 0, ...
        "quadNPeers", 0, "quadsTried", 0, "quadsMatched", 0, ...
        "quadsScaleOk", 0, "fieldNum", 1, "fieldFile", 0, "fieldName", "", ...
        "center", [], "radius", 0, "radiusDeg", 0, "prefetchedStars", [], "pix2", 0, ...
        "nVerified", 0, ...
        "indexId", 0, "healpix", 0, "hpNside", 0, "timeUsed", 0, ...
        "nindex", 0, "logodds", 0, "worstlogodds", 0, "nfield", 0, ...
        "nmatch", 0, "nconflict", 0, "ndistractor", 0, "theta", [], ...
        "matchodds", [], "refxyz", [], "refxy", [], "refstarid", [], ...
        "testperm", [], "objsTried", 0, "nbest", 0);
end
matchTemplate = cached;
end

function results = solverEngine(imageWidth, imageHeight, fieldX, fieldY, indexFiles, opts, logFileID)
% solverEngine  Run the plate-solving search.
%
%   results = solverEngine(imageWidth, imageHeight, fieldX, fieldY,
%   indexFiles, opts, logFileID) is the engine behind solveField:
%     1. Convert the scale options to a range of pixel scales, and
%        select the indexes whose quad sizes overlap it (and, with RA,
%        Dec and Radius, that are near enough), in order.
%     2. Group them into batches: one index per batch without
%        InParallel, or as many as fit in IndexMemoryLimit with it.
%     3. Prepare the field (preprocessField) and complete its struct
%        from the options.
%     4. For each depth range (by default 1-10, 11-20, ..., 191-200
%        without InParallel, or every star with it), search each batch
%        (runQuadSearch), and stop as soon as one solves.
%   solveField is the public entry point; it reads the .axy and the
%   index list and calls this.
%
%   Input Arguments
%     imageWidth, imageHeight - Image size
%       scalars, in pixels (the .axy's IMAGEW and IMAGEH)
%     fieldX, fieldY - Field star positions
%       N-by-1 double, in pixels, brightest first
%     indexFiles - The index files
%       string array, from findIndexFiles
%     opts - The options
%       solveField's name-value struct
%       ConsoleOutput and MatchAstrometrySort may be absent (taken as
%       false), for the checkpoint scripts, which pass partial structs.
%     logFileID - Log file
%       file identifier, passed to logSolver
%
%   Output Arguments
%     results - The outcome
%       struct with these fields:
%       solved               true if the field was solved.
%       mo                   The solution (MatchObj), or [].
%       bestLogOdds          Largest first-verification log-odds over
%                            every run.
%       selectedIndexFiles   The indexes searched, in order.
%       indexBatches         Cell array of the batches' file names.
%       quadScaleRangePixels One [min max] row per batch: the quad size
%                            range, in pixels, the C solver logs as
%                            "Quad scale range".
%       indexMinAB2, indexMaxAB2, indexDimquads, indexCxLessThanDx,
%       indexMeanxLessThanHalf
%                            Cell arrays, one cell per batch, one entry
%                            per index.
%       appMin, appMax       The pixel scale range, in arcseconds per
%                            pixel.
%       fmin, fmax           The quad size range, in arcseconds.
%       field                The field struct the search used.
%       numtries, nummatches, numscaleok, nVerified
%                            The C solver's counters, at the end.
%
%   Errors
%     solverEngine:noIndexesSelected  No index file was found, or none
%         is within Radius of (RA, Dec).
%     solverEngine:badScaleUnits      ScaleUnits is not one of the four.
%
%   Algorithm
%     Section 4.3 of PlateSolvingAlgorithm.md, picking which index
%     files to search, and section 1.3, the loop structure.
%
%   Porting Notes
%     Port of engine_run_job (solver/engine.c), with its depth loop,
%     the index selection and its smallest/largest fallback; of
%     onefield_run and solve_fields (solver/onefield.c); and of the
%     scale-unit conversion of augment-xylist (solver/augment-xylist.c),
%     which solve-field does before the engine runs.
%
%     IndexMemoryLimit is not an astrometry.net option. It generalizes
%     the backend config's "inparallel" choice: with InParallel, the
%     indexes are searched in batches that fit in it, each like a
%     solver_run with just those indexes; a limit larger than all the
%     indexes is one true "inparallel" search. Without InParallel, it
%     only decides how many indexes stay open between depth ranges.
%
%     The backend config file's "minwidth" and "maxwidth" are not read;
%     the engine's defaults (0.1 and 180 degrees) are used.
%
%   See also solveField, runQuadSearch, preprocessField.

verbose = opts.Verbose;
% Optional, like MatchAstrometrySort below (the checkpoint scripts pass
% their own partial opts).
consoleOutput = isfield(opts, "ConsoleOutput") && opts.ConsoleOutput;

% --- Sections A-G: scale range, index selection, batches ----------------
% (selectIndexBatches, below)
[indexBatches, selection] = selectIndexBatches(imageWidth, imageHeight, indexFiles, opts, logFileID);

% --- Section H: field preprocessing -------------------------------------
% solve_fields (onefield.c) runs solver_preprocess_field once per field,
% before the solver_run calls; it does not depend on the indexes, so its
% place here does not matter.
field = preprocessField(fieldX, fieldY, imageWidth, imageHeight);
% solver_preprocess_field then sets do_uniformize and do_dedup, which
% come from the .axy's ANVERUNI and ANVERDUP in the C pipeline; here
% they come from VerifyUniformize and VerifyDedup. do_ror stays true.
field.doUniformize = opts.VerifyUniformize;
field.doDedup = opts.VerifyDedup;
% MatchAstrometrySort: 0.97's tie order for verify_hit's sweep sort.
% Optional, since the checkpoint scripts pass partial opts.
field.matchAstrometrySort = isfield(opts, "MatchAstrometrySort") && opts.MatchAstrometrySort;
% ConsoleOutput: handleQuadHit prints each match good enough to print.
field.consoleOutput = consoleOutput;
% --crpix-center, --crpix-x and --crpix-y. The C engine reads the .axy's
% ANCRPIXC, ANCRPIX1 and ANCRPIX2, the last two as integers (so values
% are truncated, and one left unset is 0); with ANCRPIXC, solver_run sets
% CRPIX to the field center (wcs_pixel_center_for_size: 0.5 + 0.5*size).
% Its only effect is in solver_tweak2, which hands it to tweak2; it is
% carried on field, which reaches tweakWcs. [] means not set.
if opts.CrpixCenter
    field.crpix = [0.5+0.5*(field.fieldMaxX-field.fieldMinX), ...
                   0.5+0.5*(field.fieldMaxY-field.fieldMinY)];
elseif any(~isnan(opts.Crpix))
    crpixGiven = opts.Crpix;
    crpixGiven(isnan(crpixGiven)) = 0;
    field.crpix = fix(crpixGiven);
else
    field.crpix = [];
end

% firstPass is FIELD with the tie order of MATLAB's sort, for the first
% verification of each hit (see handleQuadHit); built once per solve,
% never per hit.
firstPass = field;
firstPass.matchAstrometrySort = false;
field.firstPass = firstPass;

% --- Section I: quad search ---------------------------------------------
% engine_run_job's depth loop around onefield_run's solver_run calls:
%
%   for each depth range [lo hi]:            (engine_run_job)
%       for each batch (Section G):          (onefield_run)
%           solver_run over stars lo..hi     (solve_fields -> solver_run)
%       stop as soon as one solves           (onefield_is_run_obsolete)
%
% Without InParallel the depth ranges are the engine's defaults, 1-10,
% 11-20, ..., 191-200 (engine-main.c), and every batch is one index, so
% every index gets a shallow search before any gets a deeper one. With
% InParallel there is one range covering every star ("no limit") and
% memory-bounded batches. An explicit Depth (--depth, the .axy's ANDPL
% and ANDPU) replaces the defaults in either mode.
%
% The counters (numtries, nummatches, numscaleok, nVerified, bestLogOdds
% and the CPU-time base) are reset at every solve_fields call
% (solver_reset_counters, solver_reset_best_match): once per depth range
% with InParallel, once per (depth range, index) without. The dedup and
% uniformize caches depend only on the field stars, so they are kept for
% the whole solve.
%
% searchParams: the search's settings, the same for every run, built once
% here and only read below. cpuStartTime is the one per-run value:
% runQuadSearch copies state.cpuStartTime into its own copy.
radPerArcsec = 4.8481368110953598e-06; % pi/(180*3600)
pixelScaleLower = selection.pixelScaleLower;
pixelScaleUpper = selection.pixelScaleUpper;
codeTolerance = opts.CodeTolerance;
oddsToPrint = 1e6; % engine.c's default ANODDSPR, for logToPrint
searchParams.codeTolerance = codeTolerance;
searchParams.parity = opts.Parity;
searchParams.funitsLower = pixelScaleLower;
searchParams.funitsUpper = pixelScaleUpper;
% resolve_matches' bounds on the backbone's squared angle per squared
% pixel (radians^2 per pixel^2), widened by the code tolerance.
searchParams.abscaleHigh = (pixelScaleUpper*radPerArcsec*(1 + codeTolerance))^2;
searchParams.abscaleLow = (pixelScaleLower*radPerArcsec*(1 - codeTolerance))^2;
searchParams.verifyPix = opts.PixelError;
searchParams.distractorRatio = 0.25; % include/astrometry/solver.h; not an option
searchParams.logBail = log(opts.OddsToReject);
searchParams.logToTune = log(opts.OddsToTuneUp);
% logratio_tokeep (engine.c): the default ANODDSKP, which solve-field
% never sets, capped at the solve threshold. A kept match below the solve
% threshold gets the final tweak, and the search goes on.
oddsToKeep = 1e9;
searchParams.logToKeep = min(log(oddsToKeep), log(opts.OddsToSolve));
searchParams.logToSolve = log(opts.OddsToSolve);
searchParams.logStopLooking = log(opts.OddsToStopLooking);
% matchobj_print's threshold, logratio_toprint (engine.c):
% the default ANODDSPR, capped at logratio_tokeep.
searchParams.logToPrint = min(log(oddsToPrint), searchParams.logToKeep);
% engine.c: with tweak, sp->tweak_aborder = sp->tweak_abporder = order;
% without, both are 1, since the tune-up still runs.
searchParams.doTweak = opts.Tweak;
if opts.Tweak
    searchParams.tweakAOrder = opts.TweakOrder;
else
    searchParams.tweakAOrder = 1;
end
searchParams.tweakAPOrder = searchParams.tweakAOrder;
% First verifications sort tied sweep numbers with MATLAB's sort even
% with MatchAstrometrySort: the tie order only orders the saved index
% stars, and handleQuadHit verifies again, with the exact sort, any hit
% that can be tuned up or kept. astrometrySortOrder would be about 7% of
% a solve there.
searchParams.exactSortReverify = field.matchAstrometrySort;
searchParams.consoleOutput = consoleOutput;
searchParams.useRadec = ~isnan(opts.RA) && ~isnan(opts.Dec) && ~isnan(opts.Radius);
if searchParams.useRadec
    searchParams.centerXyz = radecToXyz(opts.RA, opts.Dec);
    searchParams.searchR2 = 2*(1 - cos(deg2rad(opts.Radius)));  % deg2dist(Radius)^2
else
    searchParams.centerXyz = zeros(1, 3);
    searchParams.searchR2 = 0;
end
searchParams.cpuStartTime = 0; % set per run by runQuadSearch

% The search state, carried across runQuadSearch calls (see its help).
state.solved = false;
state.mo = [];
state.solvedIndexNo = 0; % position in the batch of the index that solved
state.bestMatch = []; % the run's best kept match, for ConsoleOutput
state.numtries = 0;
state.nummatches = 0;
% solver->numscaleok and sp->num_verified.
state.numscaleok = 0;
state.nVerified = 0;
% The CPU-time base of mo.timeUsed ("sp->starttime = usertime +
% systime"); a diagnostic that cannot match the C code's value.
state.cpuStartTime = cputime();
% The caches of computeFieldDedupExclusions and
% computeFieldUniformizeBins.
state.dedupCache = struct("maxRadius", [], "pairI", zeros(0, 1), "pairJ", zeros(0, 1), ...
    "pairD", zeros(0, 1), "uniqueStars", zeros(0, 1), "idxMap", zeros(0, 1));
state.uniformizeCache = {};
% solver_reset_best_match's "sp->best_logodds = 0".
state.bestLogOdds = 0;
% Set per index batch, below.
state.indexHandles = zeros(0, 1);
% runQuadSearch's code cache (see its help); empty until its first call.
state.codeCacheRange = [];
state.codeCacheB1 = {};
state.codeCacheB2 = {};

% Index handles: an index file is opened only when runQuadSearch first
% tries a quad against it (a call that tries none never reads the file --
% see runQuadSearch's indexHandles). Once open, the first indexes,
% in selected order, whose file sizes fit within IndexMemoryLimit stay
% open for the whole solve; any others are closed at the end of their
% own solver_run call. This only saves reading files -- it never changes
% which indexes are tried, or in what order.
fileBytes = selection.fileBytes;
bytesPerMb = 1e6;
memoryLimitBytes = opts.IndexMemoryLimit*bytesPerMb;
resident = false(numel(indexFiles), 1);
residentBytes = 0;
for k = selection.selectedIds(:)'
    if residentBytes + fileBytes(k) > memoryLimitBytes
        break;
    end
    resident(k) = true;
    residentBytes = residentBytes + fileBytes(k);
end
openHandles = containers.Map(KeyType="double", ValueType="double");
cleanupHandles = onCleanup(@() closeAllIndexHandles(openHandles));

% The depth ranges: Depth if given; otherwise every star with InParallel,
% or 1-10, 11-20, ..., 191-200 without.
if ~isempty(opts.Depth)
    depthRanges = opts.Depth;
elseif opts.InParallel
    depthRanges = [1 Inf];
else
    depthStep = 10;
    maxDepth = 200;
    depthRanges = [(1:depthStep:maxDepth-depthStep+1)', (depthStep:depthStep:maxDepth)'];
end

nField = numel(fieldX);
nBatches = numel(indexBatches);
bestLogOdds = 0;
maxFieldStars = 1000; % solver_run's cap on the field stars searched
for depthNo = 1:size(depthRanges, 1)
    % As engine_run_job and solver_run: 1-based, inclusive [lo hi],
    % capped at the field size, then at maxFieldStars; a range starting
    % past the last star does nothing.
    startStar = depthRanges(depthNo, 1);
    endStar = min([depthRanges(depthNo, 2), nField, maxFieldStars]);
    if startStar > endStar
        % solver_run returns at once, so no index was set: the "did not
        % solve" line names none.
        if consoleOutput
            nRuns = nBatches;
            if opts.InParallel
                nRuns = 1;
            end
            for runNo = 1:nRuns
                fprintf("Field 1 did not solve.\n");
            end
        end
        continue;
    end
    if opts.InParallel
        state = resetSolverCounters(state);
    end
    for batchNo = 1:nBatches
        indexBatch = indexBatches(batchNo);
        batchIds = indexBatch.ids;
        if ~opts.InParallel
            state = resetSolverCounters(state);
            logSolver(logFileID, verbose, 3, sprintf("Trying index %s...", indexBatch.fileNames));
        end
        % The batch's indexes still open from an earlier run (0 if not).
        batchHandles = zeros(numel(batchIds), 1);
        for j = 1:numel(batchIds)
            k = batchIds(j);
            if isKey(openHandles, k)
                batchHandles(j) = openHandles(k);
            end
        end

        state.indexHandles = batchHandles;
        state = runQuadSearch(field, indexBatch, searchParams, [startStar, endStar], state);
        bestLogOdds = max(bestLogOdds, state.bestLogOdds); % over every run
        if consoleOutput
            if state.solved
                fprintf("Field 1: solved with index %s.\n", ...
                    fileNameOnly(indexBatch.fileNames(state.solvedIndexNo)));
            elseif ~opts.InParallel
                printNotSolved(indexBatch.fileNames, depthRanges(depthNo, :), state.bestMatch);
            end
        end

        % Keep the handles runQuadSearch opened; close the indexes that
        % are not resident.
        for j = find(state.indexHandles(:)' > 0 & batchHandles(:)' == 0)
            openHandles(batchIds(j)) = state.indexHandles(j);
        end
        for k = batchIds(~resident(batchIds))
            if isKey(openHandles, k)
                closeIndexHandle(openHandles(k));
                remove(openHandles, k);
            end
        end
        if state.solved
            break;
        end
    end
    if state.solved
        break;
    end
    if consoleOutput && opts.InParallel
        % One search over every index: the last one tried names the run.
        printNotSolved(indexBatches(end).fileNames(end), depthRanges(depthNo, :), state.bestMatch);
    end
end
clear("cleanupHandles");

results.selectedIndexFiles = selection.selectedIndexFiles;
results.indexBatches = {indexBatches.fileNames}';
results.quadScaleRangePixels = selection.quadScaleRangePixels;
results.indexMinAB2 = {indexBatches.minAB2}';
results.indexMaxAB2 = {indexBatches.maxAB2}';
results.indexDimquads = {indexBatches.quadStars}';
results.indexCxLessThanDx = {indexBatches.cxLessThanDx}';
results.indexMeanxLessThanHalf = {indexBatches.meanXBelowHalf}';
results.appMin = selection.pixelScaleLower;
results.appMax = selection.pixelScaleUpper;
results.fmin = selection.minQuadArcsec;
results.fmax = selection.maxQuadArcsec;
results.field = field;
results.solved = state.solved;
results.mo = state.mo;
if ~isempty(results.mo)
    % Per-hit inputs of verifyHit, not part of the result.
    results.mo = rmfield(results.mo, ["prefetchedStars", "pix2"]);
end
results.numtries = state.numtries;
results.nummatches = state.nummatches;
% "Best odds encountered" is exp(results.bestLogOdds), solved or not.
% The C value is reset for every solver_run call (Section I); this is the
% largest over all of them.
results.bestLogOdds = bestLogOdds;
results.numscaleok = state.numscaleok;
results.nVerified = state.nVerified;

end

function [indexBatches, selection] = selectIndexBatches(imageWidth, imageHeight, indexFiles, opts, logFileID)
% selectIndexBatches  Select the indexes to search and batch them.
%   [indexBatches, selection] = selectIndexBatches(imageWidth,
%   imageHeight, indexFiles, opts, logFileID) does Sections A to G: the
%   scale range, the index selection (scale overlap, then RA/Dec) and the
%   batches. indexBatches is a struct array, one element per batch (the
%   indexBatch runQuadSearch takes):
%   ids                  The batch's indexes, as positions in INDEXFILES.
%   fileNames            Their file names, INDEXFILES(ids).
%   minAB2, maxAB2       Each index's squared quad size range, pixels^2
%                        (column vectors, batch order).
%   quadStars            Each index's DIMQUADS.
%   cxLessThanDx,
%   meanXBelowHalf       Each index's CXDX/CXDXLT1 flags.
%   aggregateMinAB2,
%   aggregateMaxAB2      The batch's aggregate squared quad-scale range,
%                        pixels^2 (quadScaleRangePixels' row, squared).
%   indexInfo            Struct array, one element per index: cutnside,
%                        indexId, healpix, hpNside, jitter.
% SELECTION holds the rest solverEngine needs: selectedIds and
% selectedIndexFiles (the selected indexes, in search order), fileBytes
% (every index file's size), pixelScaleLower/Upper (arcsec per pixel),
% minQuadArcsec/maxQuadArcsec and quadScaleRangePixels (one row per batch).
verbose = opts.Verbose;
consoleOutput = isfield(opts, "ConsoleOutput") && opts.ConsoleOutput;

% --- Section A: scale-unit conversion -----------------------------------
% augment-xylist's SCALE_UNITS_* switch. The C pipeline does this in
% augment_xylist, before the engine runs; solveField takes the scale as
% arguments, not through the .axy header, so it is done here.
[minPixelScale, maxPixelScale] = convertScaleToArcsecPerPix(opts.ScaleLow, opts.ScaleHigh, ...
    opts.ScaleUnits, imageWidth, logFileID, verbose);

% --- Section B: the engine's default scale bounds -----------------------
% As engine_run_job: a bound that is exactly 0 (ScaleLow's default) is
% replaced by one from the engine's default field widths, 0.1 to 180
% degrees (the backend config's "minwidth" and "maxwidth", which are not
% read). Without this, an unconstrained call would give an empty quad
% size range below, since maxAB is set only when funits_lower is not 0.
minWidthDeg = 0.1;
maxWidthDeg = 180.0;
defaultMinScale = deg2arcsecLocal(minWidthDeg)/imageWidth;
defaultMaxScale = deg2arcsecLocal(maxWidthDeg)/imageWidth;
if minPixelScale == 0.0
    minPixelScale = defaultMinScale;
end
if maxPixelScale == 0.0
    maxPixelScale = defaultMaxScale;
end
pixelScaleLower = minPixelScale;
pixelScaleUpper = maxPixelScale;

% --- Section C: RA/Dec search-radius restriction, if given --------------
useRadecCenter = ~isnan(opts.RA) && ~isnan(opts.Dec) && ~isnan(opts.Radius);
if useRadecCenter
    logSolver(logFileID, verbose, 2, sprintf( ...
        "Only searching for solutions within %g degrees of RA,Dec (%g,%g)", ...
        opts.Radius, opts.RA, opts.Dec));
    if consoleOutput
        fprintf("Only searching for solutions within %g degrees of RA,Dec (%g,%g)\n", ...
            opts.Radius, opts.RA, opts.Dec);
    end
end

% --- Section D: quad-size bounds, pixels and arcsec ----------------------
minQuadPixels = opts.QuadSizeMin*min(imageWidth, imageHeight);
maxQuadArcsec = opts.QuadSizeMax*hypot(imageWidth, imageHeight)*maxPixelScale;
minQuadArcsec = minQuadPixels*minPixelScale;

% --- Section E: read index metadata, select by scale overlap ------------
% index_overlaps_scale_range (util/index.c), with engine_add_index's
% smallest/biggest fallback (solver/engine.c).
nIndex = numel(indexFiles);
% The fields must match readIndexScaleInfo's output exactly, plus
% fileBytes (added below), or the assignment below fails.
indexMeta = repmat(struct("indexFileName", "", "indexid", 0, "indexScaleUpper", 0, ...
    "indexScaleLower", 0, "healpix", -1, "hpnside", 0, "dimquads", 4, ...
    "cxLessThanDx", false, "meanxLessThanHalf", false, "cutnside", -1, ...
    "indexJitter", 1.0, "fileBytes", 0), nIndex, 1);
for k = 1:nIndex
    fileName = char(indexFiles(k));
    scaleInfo = readIndexScaleInfo(fileName);
    listing = dir(fileName);
    scaleInfo.fileBytes = listing.bytes;
    indexMeta(k) = scaleInfo;
end

scaleUppers = [indexMeta.indexScaleUpper];
scaleLowers = [indexMeta.indexScaleLower];
overlaps = ~((minQuadArcsec > scaleUppers) | (maxQuadArcsec < scaleLowers));
candidateIds = find(overlaps);

if isempty(candidateIds) && nIndex > 0
    sizeBiggest = max(scaleUppers);
    sizeSmallest = min(scaleLowers);
    if minQuadArcsec > sizeBiggest
        candidateIds = find(scaleUppers == sizeBiggest);
    elseif maxQuadArcsec < sizeSmallest
        candidateIds = find(scaleLowers == sizeSmallest);
    else
        error("solverEngine:noScaleOverlap", ...
            "No index overlaps quad scale range [%g, %g] arcsec, and " + ...
            "neither the smallest- nor largest-scale fallback applies " + ...
            "-- this should be unreachable (mirrors engine.c's own " + ...
            "assert(0) in this branch).", minQuadArcsec, maxQuadArcsec);
    end
end

% --- Section F: RA/Dec per-index filtering, if given ---------------------
% index_is_within_range (util/index.c): an all-sky index (healpix -1) is
% always in range; any other is tested with healpixDistanceToRadec.
selectedIds = candidateIds;
if useRadecCenter
    keep = true(numel(candidateIds), 1);
    for j = 1:numel(candidateIds)
        k = candidateIds(j);
        if indexMeta(k).healpix == -1
            inRange = true;
        else
            hpDist = healpixDistanceToRadec(indexMeta(k).healpix, indexMeta(k).hpnside, opts.RA, opts.Dec);
            inRange = (hpDist <= opts.Radius);
        end
        if ~inRange
            logSolver(logFileID, verbose, 3, sprintf( ...
                "Not using index %s because it's not within %g degrees " + ...
                "of (RA,Dec) = (%g,%g)", ...
                indexMeta(k).indexFileName, opts.Radius, opts.RA, opts.Dec));
        end
        keep(j) = inRange;
    end
    selectedIds = candidateIds(keep);
end

% --- Section G: index batches and each batch's quad size range ----------
% onefield_run has two modes, chosen by the backend config's
% "inparallel" (InParallel here):
%   - inparallel: every selected index attached at once, one solver_run
%     per depth range, one "Quad scale range";
%   - otherwise: one index per solver_run, in order, for each depth
%     range (Section I), so each index is searched a few stars deeper at
%     a time.
% The two can accept different solutions for the same field.
%
% With InParallel, IndexMemoryLimit packs the selected indexes, in
% order, into batches whose total file size stays under it, each tried
% like a solver_run with just those indexes. Without InParallel every
% batch is one index (see the help above).
%
% solver_run also clamps the range to solver->quadsize_max, but only the
% standalone blind tool sets that, so QuadSizeMax affects the index
% selection (Section D) and not this range, as in solve-field.
if isempty(selectedIds)
    error("solverEngine:noIndexesSelected", ...
        "No index files were selected to search (none discovered, or none survived RA/Dec " + ...
        "filtering). Check IndexDirectory and IndexFiles, or RA, Dec and Radius.");
end

bytesPerMb = 1e6;
memoryLimitBytes = opts.IndexMemoryLimit*bytesPerMb;
if opts.InParallel
    batches = batchIndexesByMemory(selectedIds, [indexMeta.fileBytes], memoryLimitBytes);
else
    % onefield_run without inparallel: one index per solver_run, in the
    % selected order.
    batches = num2cell(selectedIds(:)');
end

logSolver(logFileID, verbose, 3, "Running blind solver:");

nBatches = numel(batches);
quadRangePixels = zeros(nBatches, 2);
% Per batch: each index's quad size range and DIMQUADS (solver_run's
% per-index check), its CXDX and CXDXLT1 flags (try_permutations'
% pruning; true for all the 4100, 4200 and 5200 indexes, but kept per
% index), and indexInfo: CUTNSIDE (verifyHit), INDEXID, HEALPIX and
% HPNSIDE (the match's fields) and JITTER.
batchCells = cell(nBatches, 1);
for batchNo = 1:nBatches
    batchIds = batches{batchNo};

    batchBytes = sum([indexMeta(batchIds).fileBytes]);
    if opts.InParallel
        logSolver(logFileID, verbose, 3, sprintf( ...
            "Batch %d/%d: %d index(es), %.1f MB (not a real astrometry.net message -- see IndexMemoryLimit)", ...
            batchNo, nBatches, numel(batchIds), batchBytes/bytesPerMb));
    end

    [minABs, maxABs] = computeQuadScaleRange([indexMeta(batchIds).indexScaleLower], ...
        [indexMeta(batchIds).indexScaleUpper], pixelScaleLower, pixelScaleUpper, opts.CodeTolerance);
    minAB2 = max(min(minABs.^2), minQuadPixels^2);
    maxAB2 = max(maxABs.^2);

    logSolver(logFileID, verbose, 3, sprintf("Quad scale range: [%g, %g] pixels", ...
        sqrt(minAB2), sqrt(maxAB2)));

    quadRangePixels(batchNo, :) = [sqrt(minAB2), sqrt(maxAB2)];
    batch.ids = batchIds;
    batch.fileNames = indexFiles(batchIds);
    batch.minAB2 = minABs(:).^2;
    batch.maxAB2 = maxABs(:).^2;
    batch.quadStars = [indexMeta(batchIds).dimquads]';
    batch.cxLessThanDx = [indexMeta(batchIds).cxLessThanDx]';
    batch.meanXBelowHalf = [indexMeta(batchIds).meanxLessThanHalf]';
    % The squared range is rebuilt from the rounded pixel range, as the
    % search always took it (quadScaleRangePixels(b, :).^2).
    batch.aggregateMinAB2 = quadRangePixels(batchNo, 1)^2;
    batch.aggregateMaxAB2 = quadRangePixels(batchNo, 2)^2;
    batch.indexInfo = struct("cutnside", num2cell([indexMeta(batchIds).cutnside]'), ...
        "indexId", num2cell([indexMeta(batchIds).indexid]'), ...
        "healpix", num2cell([indexMeta(batchIds).healpix]'), ...
        "hpNside", num2cell([indexMeta(batchIds).hpnside]'), ...
        "jitter", num2cell([indexMeta(batchIds).indexJitter]'));
    batchCells{batchNo} = batch;
end
indexBatches = vertcat(batchCells{:});

selection.selectedIds = selectedIds;
selection.selectedIndexFiles = indexFiles(selectedIds);
selection.fileBytes = [indexMeta.fileBytes];
selection.pixelScaleLower = pixelScaleLower;
selection.pixelScaleUpper = pixelScaleUpper;
selection.minQuadArcsec = minQuadArcsec;
selection.maxQuadArcsec = maxQuadArcsec;
selection.quadScaleRangePixels = quadRangePixels;
end

function printNotSolved(indexFile, depthRange, bestMatch)
% printNotSolved  Print solve-field's "Field 1 did not solve" line.
%   printNotSolved(indexFile, depthRange, bestMatch) prints it as
%   solve_fields (onefield.c) does: without the field objects when no
%   depth range was given (here [1 Inf]), and followed by a match the
%   run kept but that did not solve after its final tweak
%   (matchobj_print; record_match_callback has taken its theta and
%   testperm, so it has no hit/miss line).
if isinf(depthRange(2))
    fprintf("Field 1 did not solve (index %s).\n", fileNameOnly(indexFile));
else
    fprintf("Field 1 did not solve (index %s, field objects %d-%d).\n", ...
        fileNameOnly(indexFile), depthRange(1), depthRange(2));
end
if ~isempty(bestMatch)
    printMatchObj(bestMatch);
end
end

function name = fileNameOnly(fileName)
% fileNameOnly  The name and extension of a file path.
[~, baseName, extension] = fileparts(fileName);
name = baseName + extension;
end

function state = resetSolverCounters(state)
% resetSolverCounters  Reset the counters, as each solve_fields does.
%   Port of solver_reset_counters and solver_reset_best_match
%   (solver/solver.c), and solver_run's "solver->starttime = usertime +
%   systime".
state.numtries = 0;
state.nummatches = 0;
state.numscaleok = 0;
state.nVerified = 0;
state.bestLogOdds = 0;
state.bestMatch = []; % solver_reset_best_match
state.cpuStartTime = cputime();
end

function closeAllIndexHandles(openHandles)
% closeAllIndexHandles  Close every index handle still open.
%   The onCleanup target, for example after an error during the search.
for k = cell2mat(keys(openHandles))
    closeIndexHandle(openHandles(k));
end
remove(openHandles, keys(openHandles));
end

function batches = batchIndexesByMemory(selectedIds, fileBytes, memoryLimitBytes)
% batchIndexesByMemory  Pack indexes into batches under a size limit.
%   batches = batchIndexesByMemory(selectedIds, fileBytes,
%   memoryLimitBytes) packs selectedIds, in order, into batches whose
%   total file size stays under the limit. An index larger than the
%   limit gets a batch of its own rather than being dropped.
batches = {};
current = [];
currentBytes = 0;
for j = 1:numel(selectedIds)
    k = selectedIds(j);
    nBytes = fileBytes(k);
    if ~isempty(current) && (currentBytes + nBytes > memoryLimitBytes)
        batches{end+1} = current; %#ok<AGROW>
        current = [];
        currentBytes = 0;
    end
    current(end+1) = k; %#ok<AGROW>
    currentBytes = currentBytes + nBytes;
end
if ~isempty(current)
    batches{end+1} = current;
end
end

function [minPixelScale, maxPixelScale] = convertScaleToArcsecPerPix(scaleLow, scaleHigh, ...
    scaleUnits, imageWidth, logFileID, verbose)
% convertScaleToArcsecPerPix  The scale range in arcseconds per pixel.
%   Port of augment-xylist's SCALE_UNITS_* switch
%   (solver/augment-xylist.c).
arcsecPerArcmin = 60;
filmWidthMm = 36; % "35 mm" film is 36 mm wide
switch scaleUnits
    case "degwidth"
        logSolver(logFileID, verbose, 3, sprintf( ...
            "Scale range: %g to %g degrees wide", scaleLow, scaleHigh));
        minPixelScale = deg2arcsecLocal(scaleLow)/imageWidth;
        maxPixelScale = deg2arcsecLocal(scaleHigh)/imageWidth;
        logSolver(logFileID, verbose, 3, sprintf( ...
            "Image width %d pixels; arcsec per pixel range %g %g", ...
            imageWidth, minPixelScale, maxPixelScale));
    case "arcminwidth"
        logSolver(logFileID, verbose, 3, sprintf( ...
            "Scale range: %g to %g arcmin wide", scaleLow, scaleHigh));
        minPixelScale = (scaleLow*arcsecPerArcmin)/imageWidth;
        maxPixelScale = (scaleHigh*arcsecPerArcmin)/imageWidth;
        logSolver(logFileID, verbose, 3, sprintf( ...
            "Image width %d pixels; arcsec per pixel range %g %g", ...
            imageWidth, minPixelScale, maxPixelScale));
    case "arcsecperpix"
        logSolver(logFileID, verbose, 3, sprintf( ...
            "Scale range: %g to %g arcsec/pixel", scaleLow, scaleHigh));
        minPixelScale = scaleLow;
        maxPixelScale = scaleHigh;
    case "focalmm"
        logSolver(logFileID, verbose, 3, sprintf( ...
            "Scale range: %g to %g mm focal length", scaleLow, scaleHigh));
        maxPixelScale = deg2arcsecLocal(atan2d(filmWidthMm, 2*scaleLow))/imageWidth;
        minPixelScale = deg2arcsecLocal(atan2d(filmWidthMm, 2*scaleHigh))/imageWidth;
        logSolver(logFileID, verbose, 3, sprintf( ...
            "Image width %d pixels; arcsec per pixel range %g %g", ...
            imageWidth, minPixelScale, maxPixelScale));
    otherwise
        error("solverEngine:badScaleUnits", ...
            "ScaleUnits must be ""degwidth"", ""arcminwidth"", ""arcsecperpix"" or ""focalmm"", not ""%s"".", ...
            scaleUnits);
end
end

function arcsec = deg2arcsecLocal(degrees)
% deg2arcsecLocal  Degrees to arcseconds.
arcsecPerDeg = 3600;
arcsec = degrees*arcsecPerDeg;
end

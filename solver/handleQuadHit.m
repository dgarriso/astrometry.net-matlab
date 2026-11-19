function [matchObj, solved, kept, uniformizeCache, firstLogOdds] = handleQuadHit(indexInfo, matchObj, ...
    field, searchParams, dedupExcludedIds, uniformizeCache)
% handleQuadHit  Verify one matching quad and decide what to do with it.
%
%   [matchObj, solved, kept, uniformizeCache, firstLogOdds] =
%   handleQuadHit(indexInfo, matchObj, field, searchParams,
%   dedupExcludedIds, uniformizeCache) takes one quad whose code matched
%   the index, with a TAN WCS fitted to it, and:
%     1. Verifies it (verifyHit).
%     2. If its odds are between OddsToTuneUp and the keep threshold
%        (OddsToSolve, at most 1e9), tunes it up with an order-1 SIP fit
%        (tweakWcs) and verifies it again.
%     3. If its odds reach the keep threshold, keeps it and runs the
%        final tweak at TweakOrder. If the kept match's odds are below
%        OddsToSolve, the field is not solved by this match and the
%        search goes on. With Tweak=false there is no final tweak; with
%        a fixed CRPIX as well, the TAN WCS is moved to that CRPIX.
%   With MatchAstrometrySort, the first verification sorts tied index
%   stars with MATLAB's sort (field.firstPass), which is faster, and a
%   match that can still be tuned up or kept is verified again with the
%   exact sort. The tie order changes only the order of the saved index
%   stars, never the log-odds.
%
%   Input Arguments
%     indexInfo - The index of the match
%       struct with fields handle, cutnside, indexId, healpix, hpNside
%       and jitter (arcseconds)
%     matchObj - The match
%       MatchObj struct from runQuadSearch, with the fitted wcs, scale,
%       quad stars, center, radius, radiusDeg, pix2, nVerified and
%       prefetchedStars (see verifyHit); prefetchedStars is used only by
%       the first verification
%     field - The field
%       struct from preprocessField, as solverEngine completes it,
%       including firstPass
%     searchParams - Search settings
%       struct from solverEngine (uses logToTune, logToKeep, logToSolve,
%       logToPrint, doTweak, tweakAOrder, exactSortReverify,
%       consoleOutput, cpuStartTime and the settings verifyHit and
%       tweakWcs use)
%     dedupExcludedIds - Duplicate field stars to drop
%       column vector, from computeFieldDedupExclusions; the same for
%       every verification of the match
%     uniformizeCache - Field star groupings by grid
%       cell array, passed in and out (see computeFieldUniformizeBins)
%
%   Output Arguments
%     matchObj - The match, after verification and any tweaks
%       MatchObj struct
%     solved - The field is solved
%       logical scalar: the match's final log-odds reach OddsToSolve
%     kept - The match reached the keep threshold
%       logical scalar, true even if the match does not solve (the C
%       solver's best_match)
%     uniformizeCache - The grouping cache
%       cell array
%     firstLogOdds - Log-odds after the first verification
%       scalar, before any tune-up; runQuadSearch keeps the largest, the
%       "Best odds encountered" of a field that does not solve
%
%   Algorithm
%     Sections 5.7 and 5.8 of PlateSolvingAlgorithm.md: the
%     sequential test and the tune-up zone.
%
%   Porting Notes
%     Port of solver_handle_hit (solver/solver.c). The tune-up uses an
%     index jitter of 0, since the C code sets mo->index_jitter only
%     after it; the final tweak uses the index's JITTER.
%
%     Tweak=false (solve-field --no-tweak): no final tweak, and the
%     tune-up's SIP orders are 1 (solverEngine sets tweakAOrder and
%     tweakAPOrder). With a fixed CRPIX, the TAN WCS is moved to it
%     twice from the quad's four stars (fit_tan_wcs_move_tangent_point,
%     the !verifysip && set_crpix branch); a SIP WCS from a tune-up is
%     left as it is, so the moved TAN WCS is then not the one written.
%
%     Not ported: the predistort and pixel_xscale fitting branches,
%     which no solve-field option reaches, and fake_match (used only to
%     verify a given WCS). distance_from_quad_bonus is always true, as
%     onefield_run sets it.
%
%   See also runQuadSearch, verifyHit, tweakWcs.

% The fields of the structs used below.
indexId = indexInfo.indexId;
healpix = indexInfo.healpix;
indexNSide = indexInfo.hpNside;
indexJitter = indexInfo.jitter;
fieldW = field.width;
fieldH = field.height;
logToTune = searchParams.logToTune;
logToKeep = searchParams.logToKeep;
doTweak = searchParams.doTweak;
tweakAOrder = searchParams.tweakAOrder;
cpuStartTime = searchParams.cpuStartTime;

% solver_handle_hit's first assignments: the index's ID, healpix and
% resolution, and the image size of the WCS.
matchObj.indexId = indexId;
matchObj.healpix = healpix;
matchObj.hpNside = indexNSide;
matchObj.wcs.imagew = fieldW;
matchObj.wcs.imageh = fieldH;

% match_distance_in_pixels2 is matchObj.pix2, set per hit by runQuadSearch.
logAccept = min(logToKeep, logToTune);

matchObjIn = matchObj;
[matchObj, uniformizeCache] = verifyHit(indexInfo, matchObj, field.firstPass, searchParams, logAccept, ...
    dedupExcludedIds, uniformizeCache);

% Index star order: with MatchAstrometrySort, the first verification
% above sorts tied sweep numbers with MATLAB's sort (field.firstPass),
% not astrometrySortOrder. The order changes nothing else (log-odds,
% matches, WCS), so only a hit that can still be tuned up or kept is
% verified again, with field's own sort: a handful of hits per solve.
if searchParams.exactSortReverify && matchObj.logodds >= logAccept
    matchObjIn.prefetchedStars = []; % its own fresh star query
    [matchObj, uniformizeCache] = verifyHit(indexInfo, matchObjIn, field, searchParams, logAccept, ...
        dedupExcludedIds, uniformizeCache);
end
matchObj.prefetchedStars = []; % first verification only

% "mo->nverified = sp->num_verified++" is matchObj.nVerified, set by
% runQuadSearch before the call.

% sp->best_logodds: the log-odds after the first verification, before
% any tune-up, for every match. runQuadSearch takes the maximum.
firstLogOdds = matchObj.logodds;

% "mo->timeused = sp->timeused", with cputime in place of the C code's
% getrusage; a diagnostic that cannot match the C code's value. Read only
% for a match that can still be tuned up or kept: otherwise the caller
% discards it, and cputime costs about 9 us per verification.
if matchObj.logodds >= logAccept
    matchObj.timeUsed = cputime() - cpuStartTime;
end

if matchObj.logodds >= logToTune && matchObj.logodds < logToKeep
    % Tune-up: an order-1 SIP fit, then a second verification at the
    % logToKeep threshold, whether or not the fit succeeded (matchObj.sip
    % is [] if it did not, and verifyHit then uses matchObj.wcs).
    % The index jitter is 0 here: solver_tweak2 reads mo->index_jitter,
    % which solver_handle_hit sets only after this block. Only the final
    % tweak below uses the index's jitter.
    matchObj = tweakWcs(matchObj, field, searchParams, 0, 1, []);
    [matchObj, uniformizeCache] = verifyHit(indexInfo, matchObj, field, searchParams, logToKeep, ...
        dedupExcludedIds, uniformizeCache);
end

% matchobj_print, after the tune-up and before the final tweak, at
% solve-field's default log level.
if searchParams.consoleOutput && double(single(matchObj.logodds)) >= searchParams.logToPrint % C float logodds
    printMatchObj(matchObj);
end

kept = matchObj.logodds >= logToKeep;

if kept && doTweak
    % The final tweak, for a kept match only. If refineSipWcs gives up,
    % tweakWcs leaves matchObj unchanged and the untweaked WCS is the
    % answer. A tweak that runs replaces matchObj.logodds with its own
    % score, which can rise or collapse.
    matchObj = tweakWcs(matchObj, field, searchParams, indexJitter, tweakAOrder, []);
elseif kept && ~isempty(field.crpix)
    % No tweak, fixed CRPIX: move the TAN WCS's tangent point to CRPIX,
    % twice, fitting the quad's stars. The log-odds are not recomputed.
    movedWcs = fitTanWcs(matchObj.quadxyz, matchObj.quadpix, [], field.crpix, matchObj.wcs);
    matchObj.wcs = fitTanWcs(matchObj.quadxyz, matchObj.quadpix, [], field.crpix, movedWcs);
end

% record_match_callback (onefield.c): a kept match below the solve
% threshold (logToSolve, log(OddsToSolve)) does not solve the field, and
% the search goes on.
solved = kept && matchObj.logodds >= searchParams.logToSolve;

end

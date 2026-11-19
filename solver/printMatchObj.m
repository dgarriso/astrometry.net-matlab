function printMatchObj(matchObj)
% printMatchObj  Print a match as solve-field does.
%
%   printMatchObj(matchObj) prints what matchobj_print prints at
%   solve-field's default log level: the match's log-odds and counts,
%   its center and pixel scale, and, if it still has theta and testperm
%   (a match the solver has kept has neither), the hit/miss string of
%   the first 100 field stars in verification order. The
%   "  Hit/miss: " prefix is printed twice, as astrometry.net 0.97
%   prints it (both matchobj_print and matchobj_log_hit_miss print it).
%
%   Input Arguments
%     matchObj - The match
%       MatchObj struct, as verifyHit and tweakWcs leave it
%
%   Porting Notes
%     Port of matchobj_print, matchobj_log_hit_miss and
%     matchobj_hit_miss_string (util/matchobj.c). log-odds is rounded
%     to single precision first, since MatchObj.logodds is a C float.
%
%   See also handleQuadHit, solveField.

logOdds = double(single(matchObj.logodds)); % MatchObj.logodds is a C float
odds = sprintf("%g", exp(logOdds));
if odds == "Inf"
    odds = "inf"; % C's %g
end
fprintf("  log-odds ratio %g (%s), %d match, %d conflict, %d distractors, %d index.\n", ...
    logOdds, odds, matchObj.nmatch, matchObj.nconflict, matchObj.ndistractor, ...
    matchObj.nindex);
[ra, dec] = xyzToRadec(matchObj.center);
fprintf("  RA,Dec = (%g,%g), pixel scale %g arcsec/pix.\n", ra, dec, matchObj.scale);
if isempty(matchObj.theta) || isempty(matchObj.testperm)
    return
end
% matchobj_hit_miss_string: theta codes as in verifyHit.
hitMiss = "";
for i = 1:min(matchObj.nfield, 100)
    switch matchObj.theta(matchObj.testperm(i))
        case -1
            hitMiss = hitMiss + "-";
        case -2
            hitMiss = hitMiss + "c";
        case -3
            hitMiss = hitMiss + "f";
        case -4
            hitMiss = hitMiss + " bail";
            break
        case -5
            hitMiss = hitMiss + " stopped";
            break
        otherwise
            hitMiss = hitMiss + "+";
    end
    if i == matchObj.nbest
        hitMiss = hitMiss + "(best)";
    end
end
fprintf("  Hit/miss:   Hit/miss: %s\n", hitMiss);
end

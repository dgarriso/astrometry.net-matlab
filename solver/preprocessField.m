function results = preprocessField(fieldX, fieldY, imageWidth, imageHeight)
% preprocessField  Prepare the field stars for the search.
%
%   results = preprocessField(fieldX, fieldY, imageWidth, imageHeight)
%   sets up what the search needs about the field once, before any
%   index is tried: its bounds, its diagonal, a k-d tree of its stars
%   for verification, and the struct the search passes around.
%
%   Input Arguments
%     fieldX, fieldY - Field star positions
%       N-by-1 double, in pixels
%     imageWidth, imageHeight - Image size
%       scalars, in pixels (the .axy's IMAGEW and IMAGEH)
%
%   Output Arguments
%     results - The field
%       struct with these fields:
%       fieldMinX, fieldMaxX, fieldMinY, fieldMaxY
%                   The field's bounds: 0 to imageWidth and 0 to
%                   imageHeight.
%       fieldDiag   hypot of the width and height.
%       kdtree      A KDTreeSearcher over [fieldX fieldY], used by
%                   computeFieldDedupExclusions.
%       doUniformize, doDedup, doRor
%                   true; solverEngine sets the first two from
%                   VerifyUniformize and VerifyDedup.
%       matchAstrometrySort, consoleOutput, crpix, firstPass
%                   false, false, [] and []; solverEngine sets them.
%       x, y, xy, width, height
%                   fieldX, fieldY, [fieldX fieldY], imageWidth and
%                   imageHeight.
%
%   Algorithm
%     Section 3.7 of PlateSolvingAlgorithm.md, deduplication, which
%     uses the k-d tree.
%
%   Porting Notes
%     Port of solver_preprocess_field and find_field_boundaries
%     (solver/solver.c) and verify_field_preprocess (solver/verify.c).
%     The C code builds its own 2-D k-d tree; MATLAB's KDTreeSearcher
%     is used instead, since only the query results have to match, not
%     the tree's shape. The "pixel_xscale" and "predistort" branches of
%     solver_preprocess_field are not ported: no solve-field option
%     reaches them.
%
%   See also solverEngine, computeFieldDedupExclusions.

% --- find_field_boundaries (solver.c) -----------------------------------
% The C code recomputes the bounds from the stars only if they have not
% been set (min == max). From solve-field they always are:
% parse_job_from_qfits_header (engine.c) sets the maxima from IMAGEW and
% IMAGEH, and the minima stay 0. The branch is ported anyway.
fieldMinX = 0;
fieldMaxX = imageWidth;
fieldMinY = 0;
fieldMaxY = imageHeight;
if (fieldMinX == fieldMaxX) || (fieldMinY == fieldMaxY)
    fieldMinX = min(fieldX);
    fieldMaxX = max(fieldX);
    fieldMinY = min(fieldY);
    fieldMaxY = max(fieldY);
end
fieldDiag = hypot(fieldMaxX - fieldMinX, fieldMaxY - fieldMinY);

% --- verify_field_preprocess (verify.c) ---------------------------------
% The C code builds a 2-D k-d tree over a copy of the positions, since
% kdtree_build reorders its input; KDTreeSearcher does not, so no copy.
fieldTree = KDTreeSearcher([fieldX, fieldY]);

results.fieldMinX = fieldMinX;
results.fieldMaxX = fieldMaxX;
results.fieldMinY = fieldMinY;
results.fieldMaxY = fieldMaxY;
results.fieldDiag = fieldDiag;
results.kdtree = fieldTree;
results.doUniformize = true;
results.doDedup = true;
results.doRor = true;
results.matchAstrometrySort = false; % solverEngine sets it from MatchAstrometrySort
results.consoleOutput = false; % solverEngine sets it from ConsoleOutput
results.crpix = []; % solverEngine sets it from CrpixCenter/Crpix
results.firstPass = []; % solverEngine sets it
results.x = fieldX;
results.y = fieldY;
results.xy = [fieldX, fieldY];
results.width = imageWidth;
results.height = imageHeight;

end

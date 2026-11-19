function results = solveField(axyFileName, opts)
% solveField  Plate-solve a star list: find where on the sky it is.
%
%   solveField is the MATLAB port of astrometry.net's plate-solving
%   stage, the work astrometry.net's solve-field hands to
%   astrometry.net's astrometry-engine once the stars have been
%   extracted. It reads the star list in a .axy file
%   (written by extractStars), searches the index files for a match,
%   and returns the solution: a WCS that maps the image's pixels to
%   positions on the sky. With WriteFiles=true it also writes
%   solve-field's solution files next to the .axy.
%
%   The search works through the index files and, within each, through
%   the field stars from brightest to faintest. It forms quads of four
%   field stars, looks up each quad's shape code in the index, fits a
%   trial WCS to each matching quad, and checks that WCS against the
%   rest of the stars. The first trial whose odds of being right reach
%   OddsToSolve is the solution, refined with SIP distortion terms.
%
%   Syntax
%     results = solveField(axyFileName)
%     results = solveField(axyFileName, Name=Value)
%
%   results = solveField(axyFileName) solves the star list blind (over
%   the whole sky and every image scale) with astrometry.net's default
%   settings, against the index files in IndexDirectory.
%
%   results = solveField(axyFileName, Name=Value) also sets any of the
%   optional arguments below.
%
%   Example
%     stars = extractStars("astroImages/image.jpg", ...
%         OutputDirectory=tempdir);
%     r = solveField(stars.axyFileName, ScaleUnits="arcsecperpix", ...
%         ScaleLow=93.4, ScaleHigh=114.2, WriteFiles=true);
%
%   Input Arguments
%     axyFileName - Star list to solve
%       string scalar | character vector
%       Path to a .axy file, as written by extractStars (or by
%       astrometry.net's solve-field). Its header gives the image size
%       (IMAGEW, IMAGEH); its first table holds the stars, brightest
%       first, with X and Y in the first two columns and FLUX and
%       BACKGROUND in the next two. Required.
%
%   Name-Value Arguments: most often used
%     ScaleLow - Lower bound of the image scale
%       0 (default, no lower bound) | nonnegative scalar
%       In the units given by ScaleUnits.
%     ScaleHigh - Upper bound of the image scale
%       Inf (default, no upper bound) | positive scalar
%       In the units given by ScaleUnits.
%     ScaleUnits - Units of ScaleLow and ScaleHigh
%       "degwidth" (default) | "arcminwidth" | "arcsecperpix" |
%       "focalmm"
%       "degwidth" and "arcminwidth" give the width of the image,
%       "arcsecperpix" the size of one pixel, and "focalmm" the
%       35 mm-equivalent focal length, in millimeters, based on the
%       image width.
%     RA - Right ascension of the field center
%       NaN (default, unset) | scalar
%       In degrees. Sexagesimal (hh:mm:ss) input is not supported; convert
%       to degrees first.
%     Dec - Declination of the field center
%       NaN (default, unset) | scalar
%       In degrees.
%     Radius - Search radius around (RA, Dec)
%       NaN (default, unset) | scalar
%       Only indexes within this many degrees of (RA, Dec) are searched.
%       Ignored unless RA and Dec are also given.
%     IndexDirectory - Folders that hold the index files
%       saved setting (default) | string array
%       The default is the folders saved with astrometrySettings; there
%       is no built-in default, so IndexDirectory or IndexFiles must be
%       saved or given. Like the "add_path" lines of the backend config
%       file of astrometry.net's solve-field. Each folder is scanned, not
%       recursively, as astrometry.net's "autoindex" does (see
%       findIndexFiles), and indexes are tried in the order found.
%     WriteFiles - Write the solution files
%       false (default) | true
%       true writes "<axy name>.wcs", "<axy name>.match",
%       "<axy name>.rdls", "<axy name>.corr" and the
%       "<axy name>.solved" marker next to the .axy; nothing is
%       written if the field does not solve. If writing fails, the
%       solution is still returned, with a warning and
%       results.writeError, and none of the files is kept.
%       (astrometry.net's solve-field always writes them.)
%     ConsoleOutput - Print what astrometry.net's solve-field prints
%       false (default, print nothing) | true
%       true prints the lines astrometry.net's astrometry-engine prints
%       at solve-field's default log level: the file read, one "did not
%       solve" line per index and depth range, each match good enough
%       to tune up or keep, and the index that solved the field.
%       Independent of Verbose.
%
%   Name-Value Arguments: index selection
%     IndexFiles - Specific index files to use
%       saved setting (default, none if not saved) | string array
%       Tried before the indexes in IndexDirectory, like the "index"
%       lines of a backend config file.
%     InParallel - Search all indexes at once
%       saved setting (default, false if not saved) | true | false
%       true searches every selected index together, over every field
%       star (up to 1000). false tries them one at a time in a
%       depth-first schedule: field stars 1-10 against every index,
%       then stars 11-20, and so on to 200. The two can accept
%       different solutions for the same field. (The backend config's
%       "inparallel" setting.)
%     IndexMemoryLimit - Index memory budget
%       saved setting (default, 2048 if not saved) | positive scalar
%       In MB, using each index file's size as a proxy for its memory use.
%       With InParallel, indexes are tried in batches under this limit; a
%       limit at least the total index size gives one true "inparallel"
%       search. Without InParallel, this many MB of indexes stay open
%       between depth ranges instead of being reopened (speed only; the
%       result is the same).
%
%   Name-Value Arguments: quad matching
%     Parity - Image parities to try
%       "both" (default) | "pos" | "neg"
%       Whether the image may be mirrored relative to the sky. "pos" or
%       "neg" tries only that parity, which makes the search faster when
%       the parity is known.
%     Depth - Ranges of field stars to try, by brightness rank
%       zeros(0,2) (default) | N-by-2 matrix of positive integers
%       Each row is a [low high] range of rank (1 is the brightest star),
%       tried in order; each range adds the quads whose faintest star falls
%       in it. The default is the engine's own: [1 10; 11 20; ...; 191 200]
%       without InParallel, or every star (up to 1000) with it.
%     QuadSizeMin - Smallest quad to try
%       0.1 (default) | positive scalar
%       As a fraction of the smaller image dimension.
%     QuadSizeMax - Largest quad to try
%       1.0 (default) | positive scalar
%       As a fraction of the image diagonal.
%     CodeTolerance - Matching distance for quad codes
%       0.01 (default) | positive scalar
%       How close the shape code of a field quad must be to that of an
%       index quad for the two to match.
%     PixelError - Positional error of the field stars
%       1.0 (default) | positive scalar
%       In pixels; used in verification.
%
%   Name-Value Arguments: verification
%     VerifyUniformize - Uniformize the field stars in verification
%       true (default) | false
%       false scores the field stars in brightness order, without first
%       spreading them evenly over a grid.
%     VerifyDedup - Deduplicate the field stars in verification
%       true (default) | false
%       false keeps field stars that lie close to a brighter one, instead
%       of dropping them as duplicates. astrometry.net's solve-field never
%       deduplicates (it always writes ANVERDUP = F to the .axy, so its
%       --no-verify-dedup changes nothing); the default here keeps the
%       solver's own default, deduplication on. Tested against
%       solve-field, the results have been the same either way.
%     OddsToTuneUp - Odds at which to tune up a match
%       1e6 (default) | positive scalar
%       A match this good, but not good enough to solve, is refined and
%       tested again.
%     OddsToSolve - Odds at which the field is solved
%       1e9 (default) | positive scalar
%       A match this good solves the field.
%     OddsToReject - Odds at which a match is rejected
%       1e-100 (default) | positive scalar
%       Verification of a match stops, and the match is rejected, once its
%       odds fall below this.
%     OddsToStopLooking - Odds at which to stop adding stars
%       Inf (default) | positive scalar
%       Verification of a match stops once its odds pass this.
%
%   Name-Value Arguments: WCS fitting
%     Tweak - Fit SIP distortion terms to the solution
%       true (default) | false
%       false skips the final SIP fit: the solution is a TAN WCS,
%       unless a tune-up already fitted linear SIP terms. See Porting
%       Notes.
%     TweakOrder - Polynomial order of the SIP distortion terms
%       2 (default) | positive integer
%       Used when Tweak is true.
%     CrpixCenter - Put the WCS reference pixel at the image center
%       false (default) | true
%       true puts the reference pixel (CRPIX) of the solution at the center
%       of the image.
%     Crpix - WCS reference pixel
%       [NaN NaN] (default, unset) | 1-by-2 vector
%       [x y] in FITS (1-based) pixel coordinates. Truncated to integers,
%       as the engine reads them from the .axy header as integers; one left
%       NaN counts as 0. Giving both Crpix and CrpixCenter is an error.
%
%   Name-Value Arguments: other
%     Verbose - Amount of logging
%       0 (default) | 1 | 2 | 3
%       astrometry.net's log levels (util/log.h): 0 none, 1 errors, 2
%       messages, 3 verbose. Above 0, the log goes to "<axy name>.log" next
%       to the .axy.
%     MatchAstrometrySort - Reproduce astrometry.net 0.97's sort order
%       true (default) | false
%       true sorts the index stars in verification with
%       astrometrySortOrder, which puts tied values in the same order as
%       astrometry.net 0.97 does; false uses MATLAB's stable sort (the tie
%       order of glibc and of astrometry.net 0.78).
%
%   Output Arguments
%     results - The outcome of the search
%       struct with these fields:
%       solved       true if the field was solved.
%       mo           The accepted match, or [] if the field did not
%                    solve: the port of astrometry.net's MatchObj
%                    struct, with the same field names where they
%                    exist in C. Among them:
%                      wcs        The TAN solution (a tan_t struct).
%                      sip        The TAN-SIP solution (a sip_t
%                                 struct), or [] without one.
%                      logodds    Natural log of the odds that the
%                                 match is right.
%                      nmatch, ndistractor, nconflict
%                                 Field stars that matched an index
%                                 star, did not, or conflicted.
%                      indexId, healpix
%                                 The index and the healpix tile of
%                                 the matching quad.
%                      center, radiusDeg, scale
%                                 Field center (unit vector), radius
%                                 (degrees) and pixel scale
%                                 (arcseconds per pixel).
%                    getSolutionSip(results.mo) returns the solution as
%                    a sip_t in either case.
%       bestLogOdds  The largest log-odds of any match tested, solved
%                    or not (the "Best odds encountered" of
%                    astrometry.net's astrometry-engine is
%                    exp(bestLogOdds)).
%       axyFileName  The input .axy file name.
%       indexFiles   The index files that were searched, a string
%                    array.
%       writeError   [] normally; the MException if writing the
%                    solution files failed.
%
%   Errors and Warnings
%     solveField:notAnAxyFile      (error) axyFileName does not end in
%                                  .axy.
%     solveField:conflictingCrpix  (error) Both Crpix and CrpixCenter
%                                  were given.
%     solveField:invalidDepth      (error) A Depth row has low > high.
%     solveField:noIndexes         (error) IndexDirectory and IndexFiles
%                                  are both empty: none was given and
%                                  none is saved with
%                                  astrometrySettings.
%     solveField:cannotOpenLogFile (error) Verbose > 0 and the log file
%                                  cannot be created.
%     solverEngine:noIndexesSelected
%                                  (error) No index files were found,
%                                  or none is within Radius of
%                                  (RA, Dec).
%     solveField:writeFailed       (warning) The field solved, but the
%                                  solution files could not be
%                                  written.
%     Argument validation errors, and errors from reading the .axy or
%     the index files, are passed through unchanged.
%
%   Algorithm
%     Parts 3 to 6 of PlateSolvingAlgorithm.md, in the loop structure
%     of section 1.3:
%       - 1.3 The loop structure: solverEngine and runQuadSearch
%       - 3 Quad building: selectQuadCandidates, checkQuadScale,
%         checkQuadInbox, computeQuadCode and permuteQuadCode
%       - 3.7 Deduplication: preprocessField and
%         computeFieldDedupExclusions
%       - 4.3 Picking which index files to search: findIndexFiles,
%         readIndexScaleInfo and solverEngine
%       - 4.4 to 4.7 The k-d tree and its search: openIndexHandle,
%         indexCommand, kdtreeRangeSearch and queryIndexStars
%       - 5 Verification: handleQuadHit, verifyHit and
%         scoreStarMatches
%       - 6.2 Initial fit from four points: fitTanWcs
%       - 6.3 to 6.6 Refit, SIP terms and the tweak loop: tweakWcs,
%         refineSipWcs and fitSipWcs
%       - 6.7 Final outputs: writeSolutionOutputs
%
%   Porting Notes
%     Ports the following from astrometry.net 0.97:
%       - astrometry-engine (solver/engine-main.c, solver/engine.c)
%       - onefield, the per-field driver (solver/onefield.c)
%       - the solver (solver/solver.c) and verification
%         (solver/verify.c)
%       - WCS fitting (util/fit-wcs.c, solver/tweak2.c,
%         util/sip-utils.c)
%       - index files and their k-d trees (util/index.c, libkd/)
%       - the solution files (util/matchfile.c, solver/solvedfile.c
%         and the writers in solver/onefield.c)
%
%     The ported code attempts to produce the same solution and
%     solution files as astrometry.net's solve-field, including which
%     index and quad solve the field when more than one could.
%
%     solve-field passes its options to astrometry-engine as keywords
%     in the .axy header, written by astrometry.net's augment-xylist.
%     solveField takes them as arguments instead and reads only IMAGEW
%     and IMAGEH from the header, so the solve-field options recorded
%     in a .axy that solve-field wrote are ignored.
%
%     Index files are read directly, with fread and memmapfile, not
%     through a FITS library. astrometrySettings takes the place of
%     the backend config file.
%
%     Tweak=false does what solve-field's --no-tweak does: no final
%     SIP fit, linear SIP terms in tune-ups, and, with a fixed CRPIX,
%     the TAN WCS moved to that CRPIX.
%
%     Not ported from astrometry.net:
%       - log level 4 (LOG_ALL, solve-field -v -v -v -v)
%       - sexagesimal RA and Dec
%
%     Each name-value argument and the option of astrometry.net's
%     solve-field that does the same. A dash means there is
%     none; "(false)" marks an option that does what false does.
%
%     MATLAB Name-Value    astrometry.net
%     Argument             solve-field option
%     -------------------  ------------------------------
%     ScaleLow             -L, --scale-low
%     ScaleHigh            -H, --scale-high
%     ScaleUnits           -u, --scale-units
%     RA                   -3, --ra
%     Dec                  -4, --dec
%     Radius               -5, --radius
%     IndexDirectory       --index-dir
%     WriteFiles           -
%     ConsoleOutput        -
%     IndexFiles           --index-file
%     InParallel           -
%     IndexMemoryLimit     -
%     Parity               -8, --parity
%     Depth                -d, --depth
%     QuadSizeMin          -q, --quad-size-min
%     QuadSizeMax          -Q, --quad-size-max
%     CodeTolerance        -c, --code-tolerance
%     PixelError           -E, --pixel-error
%     VerifyUniformize     --no-verify-uniformize (false)
%     VerifyDedup          --no-verify-dedup (false)
%     OddsToTuneUp         --odds-to-tune-up
%     OddsToSolve          --odds-to-solve
%     OddsToReject         --odds-to-reject
%     OddsToStopLooking    --odds-to-stop-looking
%     Tweak                -T, --no-tweak (false)
%     TweakOrder           -t, --tweak-order
%     CrpixCenter          --crpix-center
%     Crpix                --crpix-x, --crpix-y
%     Verbose              -v
%     MatchAstrometrySort  -
%
%     Solving and solution-file options of astrometry.net's solve-field
%     that are not supported:
%       - --cpulimit and --cancel
%       - --predistort, --verify and --verify-ext
%       - --config or --backend-config (astrometrySettings takes the
%         place of the config file) and --batch
%       - --out, --wcs, --match, --rdls, --corr, --solved and --solved-in
%         (the files are always named after the .axy)
%       - --sort-rdls, --tag, --tag-all and --scamp-ref
%
%   See also solveImage, extractStars, astrometrySettings,
%   getSolutionSip, findIndexFiles.

arguments
    axyFileName (1,:) char {mustBeFile, mustBeAxyFile}

    % Index selection
    opts.IndexDirectory (1,:) string = astrometrySettings().IndexDirectory
    opts.IndexFiles (1,:) string = astrometrySettings().IndexFiles
    opts.InParallel (1,1) logical = astrometrySettings().InParallel
    opts.IndexMemoryLimit (1,1) double {mustBePositive} = astrometrySettings().IndexMemoryLimit

    % Field scale
    opts.ScaleLow (1,1) double {mustBeNonnegative} = 0
    opts.ScaleHigh (1,1) double {mustBePositive} = Inf
    opts.ScaleUnits (1,1) string {mustBeMember(opts.ScaleUnits, ...
        ["degwidth", "arcminwidth", "arcsecperpix", "focalmm"])} = "degwidth"

    % Field position
    opts.RA (1,1) double = NaN
    opts.Dec (1,1) double = NaN
    opts.Radius (1,1) double = NaN

    % Quad matching
    opts.Parity (1,1) string {mustBeMember(opts.Parity, ["both", "pos", "neg"])} = "both"
    opts.Depth (:,2) double {mustBeInteger, mustBePositive} = zeros(0, 2)
    opts.QuadSizeMin (1,1) double {mustBePositive} = 0.1
    opts.QuadSizeMax (1,1) double {mustBePositive} = 1.0
    opts.CodeTolerance (1,1) double {mustBePositive} = 0.01
    opts.PixelError (1,1) double {mustBePositive} = 1.0

    % Verification
    opts.VerifyUniformize (1,1) logical = true
    opts.VerifyDedup (1,1) logical = true
    opts.MatchAstrometrySort (1,1) logical = true

    % Odds thresholds
    opts.OddsToTuneUp (1,1) double {mustBePositive} = 1e6
    opts.OddsToSolve (1,1) double {mustBePositive} = 1e9
    opts.OddsToReject (1,1) double {mustBePositive} = 1e-100
    opts.OddsToStopLooking (1,1) double {mustBePositive} = Inf

    % WCS fitting
    opts.Tweak (1,1) logical = true
    opts.TweakOrder (1,1) double {mustBeInteger, mustBePositive} = 2
    opts.CrpixCenter (1,1) logical = false
    opts.Crpix (1,2) double = [NaN NaN]

    % Output files
    opts.WriteFiles (1,1) logical = false

    % Diagnostics
    opts.Verbose (1,1) double {mustBeInteger, mustBeMember(opts.Verbose, [0 1 2 3])} = 0
    opts.ConsoleOutput (1,1) logical = false
end

if opts.CrpixCenter && any(~isnan(opts.Crpix))
    error("solveField:conflictingCrpix", ...
        "CrpixCenter and Crpix are mutually exclusive -- give only one.");
end
if isempty(opts.IndexDirectory) && isempty(opts.IndexFiles)
    error("solveField:noIndexes", "No index files: give IndexDirectory or " + ...
        "IndexFiles, or save their folders once with astrometrySettings.");
end
if any(opts.Depth(:, 1) > opts.Depth(:, 2))
    % As parse_depth_string (solver/solverutils.c): "max must be >= min".
    error("solveField:invalidDepth", ...
        "Each Depth range must be [low high] with low <= high.");
end

logFileID = 1;
if opts.Verbose > 0
    [axyFolder, axyName] = fileparts(axyFileName);
    logFileName = fullfile(axyFolder, axyName + ".log");
    [logFileID, reason] = fopen(logFileName, "w");
    if logFileID == -1
        error("solveField:cannotOpenLogFile", ...
            "Could not open log file '%s' for writing: %s", logFileName, reason);
    end
end
logCloser = onCleanup(@() closeLogFile(logFileID));

if opts.ConsoleOutput
    fprintf("Reading file ""%s""...\n", axyFileName);
end
axyFptr = matlab.io.fits.openFile(axyFileName, "READONLY");
axyCloser = onCleanup(@() matlab.io.fits.closeFile(axyFptr));
imageWidth = matlab.io.fits.readKey(axyFptr, "IMAGEW");
imageHeight = matlab.io.fits.readKey(axyFptr, "IMAGEH");
if ischar(imageWidth) || isstring(imageWidth)
    imageWidth = str2double(imageWidth);
end
if ischar(imageHeight) || isstring(imageHeight)
    imageHeight = str2double(imageHeight);
end

% The SOURCES binary table (extension 1, HDU 2), read by column position
% in writeAxy's order: X, Y, FLUX, BACKGROUND.
matlab.io.fits.movAbsHDU(axyFptr, 2);
fieldX = double(matlab.io.fits.readCol(axyFptr, 1));
fieldY = double(matlab.io.fits.readCol(axyFptr, 2));
if opts.WriteFiles
    % FLUX and BACKGROUND are needed only by writeCorrFile. They stay in
    % the .axy's row order, the order the match's theta indexes.
    fieldFlux = double(matlab.io.fits.readCol(axyFptr, 3));
    fieldBackground = double(matlab.io.fits.readCol(axyFptr, 4));
end
clear("axyCloser"); % closes the .axy file

indexFiles = findIndexFiles(opts.IndexDirectory, opts.IndexFiles);

engineResults = solverEngine(imageWidth, imageHeight, fieldX, fieldY, ...
    indexFiles, opts, logFileID);

results.solved = engineResults.solved;
results.mo = engineResults.mo;
results.axyFileName = axyFileName;
results.indexFiles = engineResults.selectedIndexFiles;
% onefield.c's "Best odds encountered" diagnostic, solved or not.
results.bestLogOdds = engineResults.bestLogOdds;
results.writeError = [];

% The solution files, named as solve-field names them: "<axy name>.<ext>".
% A failure while writing them must not lose the solution: it becomes a
% warning and results.writeError, and no output file of this solve is
% kept, so a partial set is never mistaken for a complete one (the
% .solved file, written last, marks a complete set).
if opts.WriteFiles && results.solved
    [axyFolder, axyName] = fileparts(axyFileName);
    if isempty(axyFolder)
        axyFolder = pwd();
    end
    outBase = fullfile(axyFolder, axyName);
    outputFiles = outBase + [".match", ".rdls", ".wcs", ".corr", ".solved"];
    solvedFile = outBase + ".solved";
    if opts.ConsoleOutput
        fprintf("Field 1 solved: writing to file %s to indicate this.\n", solvedFile);
    end
    try
        writeSolutionOutputs(results.mo, [fieldX, fieldY], fieldFlux, fieldBackground, outputFiles);
        writeSolvedFile(solvedFile);
    catch err
        results.writeError = err;
        for fileName = outputFiles(isfile(outputFiles))
            delete(fileName);
        end
        logSolver(logFileID, opts.Verbose, 1, sprintf( ...
            "Writing the output files failed: %s", err.message));
        warning("solveField:writeFailed", ...
            "The field solved, but writing its output files failed:\n  %s\n" + ...
            "The solution is in the returned results; no output files were kept. " + ...
            "Check that ""%s"" is writable and has free space.", err.message, axyFolder);
    end
end

end

function writeSolvedFile(fileName)
% writeSolvedFile  Write the ".solved" marker file.
%   writeSolvedFile(fileName) writes a single 0x01 byte to fileName: one
%   byte per field, 1 meaning solved, for the .axy's one field. Raises
%   solveField:cannotWriteSolvedFile if it cannot.
%
%   Port of solvedfile_set (solver/solvedfile.c).
[fileID, reason] = fopen(fileName, "w");
if fileID == -1
    error("solveField:cannotWriteSolvedFile", ...
        "Could not create '%s': %s", fileName, reason);
end
fwrite(fileID, 1, "uint8");
if fclose(fileID) ~= 0
    error("solveField:cannotWriteSolvedFile", "Could not close '%s'.", fileName);
end
end

function mustBeAxyFile(fileName)
% mustBeAxyFile  Validate that a file name ends in .axy.
%   mustBeAxyFile(fileName) raises solveField:notAnAxyFile unless
%   fileName has the .axy extension, in any case.
[~, ~, extension] = fileparts(fileName);
if ~strcmpi(extension, ".axy")
    error("solveField:notAnAxyFile", ...
        "Expected a "".axy"" file (as written by extractStars), got '%s'.", extension);
end
end

function closeLogFile(fileID)
% closeLogFile  Close the log file, unless it is standard output.
%   closeLogFile(fileID) closes fileID, except fileID 1 (standard
%   output), which is used when no log file was opened.
if fileID ~= 1
    fclose(fileID);
end
end

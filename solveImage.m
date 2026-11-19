function results = solveImage(imageFileName, extractOpts, solveOpts, opts)
% solveImage  Plate-solve an image: find its stars, work out where on
%   the sky they are, and optionally plot the result.
%
%   solveImage is the MATLAB port of astrometry.net's "solve-field"
%   command. It runs the three steps solve-field runs, each of which is
%   also a public function that can be called on its own:
%     1. extractStars finds the stars in the image and writes them to
%        "<image name>.axy".
%     2. solveField plate-solves that star list and, if it solves,
%        writes the solution files: .wcs, .match, .rdls, .corr and
%        .solved.
%     3. If the field solved and CreatePlots is true, createPlots draws
%        solve-field's three plots: "<image name>-objs.png",
%        "<image name>-indx.png" and "<image name>-ngc.png".
%   Every output file goes into one folder, by default the image's own
%   folder, as with solve-field. For a JPEG, PNG, TIFF or raw image, the
%   grayscale .pgm and .fits copies that extractStars makes are deleted
%   once solveField has finished; the .axy is kept.
%
%   Syntax
%     results = solveImage(imageFileName)
%     results = solveImage(imageFileName, Name=Value)
%
%   results = solveImage(imageFileName) solves the image with
%   astrometry.net's default settings: a blind solve over the whole sky
%   and every image scale.
%
%   results = solveImage(imageFileName, Name=Value) also sets any of
%   the optional arguments below. They include every optional argument
%   of extractStars and of solveField, with the same names, validation
%   and defaults except where noted.
%
%   Example
%     r = solveImage("astroImages/image.jpg", ...
%         ScaleUnits="arcsecperpix", ScaleLow=93.4, ScaleHigh=114.2, ...
%         CreatePlots=true);
%
%   Input Arguments
%     imageFileName - Image to solve
%       string scalar | character vector
%       Path to a JPEG (.jpg, .jpeg), PNG (.png), TIFF (.tif, .tiff),
%       FITS (.fits, .fit, .fts) or camera raw (.cr2, .cr3, .nef, .nrw,
%       .arw, .raf, .orf, .rw2, .pef, .dng) image; see extractStars for
%       how each is read. Required.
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
%     CreatePlots - Draw the plots of astrometry.net's solve-field
%       false (default) | true
%       true draws "<image name>-objs.png", "<image name>-indx.png" and
%       "<image name>-ngc.png" next to the solution files (see
%       createPlots). Nothing is plotted if the field does not solve, or if
%       its solution files could not be written (a warning says so). By
%       default, astrometry.net's solve-field draws them.
%     OutputDirectory - Folder for every output file
%       "" (default) | string scalar | character vector
%       The .axy, the solution files and the plots all go here. Created if
%       it does not exist. "" means the image's own folder.
%     ConsoleOutput - Print what astrometry.net's solve-field prints
%       false (default, print nothing) | true
%       true prints what astrometry.net's solve-field prints at its
%       default log level, including solveImage's own lines: the input
%       file, "Solving...", and the field center, size, rotation and
%       parity. Lines about steps the port does not have (image2pnm,
%       the /tmp source plot, the ".new" FITS file) are left out.
%       Passed to extractStars, solveField and createPlots.
%     DownsampleFactor - Downsample the image before finding stars
%       0 (default, none) | nonnegative integer
%       Downsampling a large image makes extraction much faster. 0 and 1
%       both use the image at full resolution, but differ for an 8-bit
%       image (a JPEG, an 8-bit PNG or TIFF, or a FITS image with
%       BITPIX = 8): 0, like solve-field with no --downsample, uses
%       astrometry.net's 8-bit method (a sliding-median background,
%       slower on large images, and the 8-bit defaults of
%       PeakSignificance and SaddleSignificance); 1, like --downsample
%       1, uses the method every other image uses.
%
%   Name-Value Arguments: star extraction (see extractStars)
%     HalfBox - Half-size of the background-estimate box
%       100 (default) | positive integer
%       In pixels of the downsampled image. Written to the .axy header as
%       "HALFBOX". The 8-bit method (see DownsampleFactor) reduces it to
%       fit an image smaller than 2*HalfBox+1 pixels, as astrometry.net
%       does.
%     PsfSigma - Width of the assumed Gaussian point-spread function
%       1.0 (default) | positive scalar
%       A standard deviation (sigma) in pixels, not a FWHM.
%     NoiseSigma - Fixed image noise level
%       0 (default, estimate it) | nonnegative scalar
%       In image pixel units.
%     PeakSignificance - Minimum significance of a peak
%       0 (default: 8, or 4 for an 8-bit image with DownsampleFactor 0) |
%       nonnegative scalar
%       In units of the noise sigma.
%     SaddleSignificance - Saddle level that joins two peaks
%       0 (default: 5, or 2 for an 8-bit image with DownsampleFactor 0) |
%       nonnegative scalar
%       Two peaks joined by a saddle more significant than this (in noise
%       sigmas) are one object.
%     MaxObjectSize - Largest object that is deblended
%       2000 (default) | positive integer
%       In pixels.
%     GlobalBackground - Fixed global background level
%       0 (default) | scalar
%       Added to the detection limit and moved from each star's flux to its
%       background. A nonzero value also turns off the median background
%       subtraction, as NoBackgroundSubtraction does.
%     NoBackgroundSubtraction - Skip the median background subtraction
%       false (default) | true
%       true finds the stars in the image as it is, for an image whose
%       background is already near zero.
%     MaxObjects - The maximum number of objects to keep
%       0 (default, keep all) | nonnegative integer
%       Keeps the first MaxObjects of the brightness-sorted, uniformized
%       star list (the final cut of astrometry.net's augment-xylist).
%     Invert - Negate the image before finding stars
%       false (default) | true
%       For black-on-white images.
%
%   Name-Value Arguments: index selection (see solveField)
%     IndexDirectory - Folders that hold the index files
%       saved setting (default) | string array
%       The default is the folders saved with astrometrySettings; there
%       is no built-in default, so IndexDirectory or IndexFiles must be
%       saved or given. Like the "add_path" lines of the backend config
%       file of astrometry.net's solve-field. Each folder is scanned, not
%       recursively, as astrometry.net's "autoindex" does (see
%       findIndexFiles), and indexes are tried in the order found.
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
%       With InParallel, indexes are tried in batches under this limit.
%       Without it, this many MB of indexes stay open between depth ranges
%       instead of being reopened (speed only; the result is the same).
%
%   Name-Value Arguments: quad matching (see solveField)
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
%   Name-Value Arguments: verification (see solveField)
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
%   Name-Value Arguments: WCS fitting (see solveField)
%     Tweak - Fit SIP distortion terms to the solution
%       true (default) | false
%       false skips the final SIP fit: the solution is a TAN WCS,
%       unless a tune-up already fitted linear SIP terms.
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
%   Name-Value Arguments: output and diagnostics
%     WriteFiles - Write the solution files
%       true (default) | false
%       true writes "<image name>.wcs", "<image name>.match",
%       "<image name>.rdls", "<image name>.corr" and the
%       "<image name>.solved" marker next to the .axy; nothing is
%       written if the field does not solve. The plots are drawn from
%       these files, so CreatePlots=true with WriteFiles=false is an
%       error.
%       (In solveField the default is false.)
%     Verbose - Amount of logging
%       0 (default) | 1 | 2 | 3
%       astrometry.net's log levels (util/log.h): 0 none, 1 errors, 2
%       messages, 3 verbose. Above 0, the log goes to "<image name>.log"
%       next to the .axy.
%     MatchAstrometrySort - Reproduce astrometry.net 0.97's sort order
%       true (default) | false
%       true sorts with astrometrySortOrder, which puts tied values in the
%       same order as astrometry.net 0.97 does; false uses MATLAB's stable
%       sort (the tie order of glibc and of astrometry.net 0.78). Passed to
%       extractStars and solveField.
%
%   Output Arguments
%     results - What was found and written
%       struct with these fields:
%       solved           true if the field was solved.
%       solution         The solution as astrometry.net's solve-field
%                        reports it (read back from the .wcs file), or
%                        [] if the field did not solve:
%                          ra, dec       Field center, in degrees.
%                          pixelScale    Arcseconds per pixel.
%                          fieldWidth, fieldHeight
%                                        Field size, in fieldUnits.
%                          fieldUnits    "arcseconds", "arcminutes" or
%                                        "degrees".
%                          rotation      Up is this many degrees E of
%                                        N.
%                          parity        "pos" or "neg".
%                          wcs           The TAN-SIP solution, a sip_t
%                                        struct (see plotHelpers.readWcs).
%       objects          Constellations, named stars and NGC/IC objects
%                        in the field (solve-field's "Your field
%                        contains:" list), as a string array. Empty
%                        unless plots were made.
%       extraction       extractStars' results struct.
%       solve            solveField's results struct.
%       files            Struct of the names of the files written: axy,
%                        wcs, match, rdls, corr, solved, objsPlot,
%                        indxPlot and ngcPlot ("" for any not written).
%       outputDirectory  The folder the files were written to.
%       timing           Struct of seconds spent: extract, solve, plots
%                        and total.
%
%   Errors and Warnings
%     solveImage:plotsNeedFiles  (error) CreatePlots is true but
%                                WriteFiles is false.
%     solveImage:noIndexes       (error) IndexDirectory and IndexFiles
%                                are both empty: none was given and
%                                none is saved with astrometrySettings.
%     solveImage:plotsSkipped    (warning) The field solved, but the
%                                solution files could not be written,
%                                so no plots were made.
%     Argument validation errors, and errors from extractStars,
%     solveField and createPlots, are passed through unchanged.
%
%   Algorithm
%     The whole pipeline of PlateSolvingAlgorithm.md, section 1.2:
%     extractStars is stage 1 (Part 2), and solveField is stages 2-8
%     (Parts 3-6). The plots are not covered there.
%
%   Porting Notes
%     Ports the following from astrometry.net 0.97:
%       - solve-field (solver/solve-field.c)
%       - the extraction half of augment_xylist
%         (solver/augment-xylist.c)
%
%     The ported code attempts to produce the same solution, output
%     files and plots as solve-field.
%
%     Not ported from astrometry.net:
%       - image2pnm (images are read directly)
%       - the ".new" FITS file
%       - the /tmp source plot
%       - sexagesimal RA and Dec
%
%     Each name-value argument and the option of astrometry.net's
%     solve-field or image2xy that does the same. A dash means there is
%     none; "(false)" marks an option that does what false does.
%
%     MATLAB Name-Value        astrometry.net                  astrometry.net
%     Argument                 solve-field option              image2xy option
%     -----------------------  ------------------------------  ---------------
%     ScaleLow                 -L, --scale-low                 -
%     ScaleHigh                -H, --scale-high                -
%     ScaleUnits               -u, --scale-units               -
%     RA                       -3, --ra                        -
%     Dec                      -4, --dec                       -
%     Radius                   -5, --radius                    -
%     CreatePlots              -p, --no-plots (false)          -
%     OutputDirectory          -D, --dir                       -
%     ConsoleOutput            -                               -
%     DownsampleFactor         -z, --downsample                -d
%     HalfBox                  -                               -s
%     PsfSigma                 -                               -w
%     NoiseSigma               --sigma                         -g
%     PeakSignificance         --nsigma                        -p
%     SaddleSignificance       -                               -a
%     MaxObjectSize            -                               -m
%     GlobalBackground         -                               -G
%     NoBackgroundSubtraction  --no-background-subtraction     -b
%     MaxObjects               --objs                          -
%     Invert                   --invert                        -
%     IndexDirectory           --index-dir                     -
%     IndexFiles               --index-file                    -
%     InParallel               -                               -
%     IndexMemoryLimit         -                               -
%     Parity                   -8, --parity                    -
%     Depth                    -d, --depth                     -
%     QuadSizeMin              -q, --quad-size-min             -
%     QuadSizeMax              -Q, --quad-size-max             -
%     CodeTolerance            -c, --code-tolerance            -
%     PixelError               -E, --pixel-error               -
%     VerifyUniformize         --no-verify-uniformize (false)  -
%     VerifyDedup              --no-verify-dedup (false)       -
%     OddsToTuneUp             --odds-to-tune-up               -
%     OddsToSolve              --odds-to-solve                 -
%     OddsToReject             --odds-to-reject                -
%     OddsToStopLooking        --odds-to-stop-looking          -
%     Tweak                    -T, --no-tweak (false)          -
%     TweakOrder               -t, --tweak-order               -
%     CrpixCenter              --crpix-center                  -
%     Crpix                    --crpix-x, --crpix-y            -
%     WriteFiles               -                               -
%     Verbose                  -v                              -
%     MatchAstrometrySort      -                               -
%
%     Options of astrometry.net's solve-field that are not supported:
%       - input: --files-on-stdin, --batch, --fits-image (the file
%         extension decides) and --extension (the primary HDU is always
%         read)
%       - star-list input: --fields, --width, --height, --x-column,
%         --y-column, --sort-column and --sort-ascending (solveImage takes
%         images only; solveField reads a .axy)
%       - source extraction: --use-source-extractor,
%         --source-extractor-config, --source-extractor-path,
%         --no-remove-lines, --uniformize, --resort and --xscale
%       - solving: --cpulimit, --cancel, --predistort, --guess-scale,
%         --verify, --verify-ext, and --config or --backend-config
%         (astrometrySettings takes the place of the config file)
%       - output file names: --out, --wcs, --match, --rdls, --corr,
%         --solved, --solved-in, --axy, --temp-axy, --keep-xylist, --pnm
%         and --force-ppm (the files are always named after the image)
%       - extra outputs: --new-fits, --index-xyls, --kmz, --scamp,
%         --scamp-config, --scamp-ref, --sort-rdls, --tag and --tag-all
%       - plots: --plot-scale and --plot-bg
%       - running: --overwrite, --continue and --skip-solved (existing
%         output files are always overwritten), --just-augment,
%         --dont-augment, --temp-dir, --no-delete-temp, --timestamp,
%         --use-wget, --version and --help
%
%     An existing WCS in a FITS image's header is never verified: the port
%     behaves as if --no-verify were given.
%
%   See also extractStars, solveField, createPlots, astrometrySettings.

arguments
    imageFileName (1,:) char {mustBeFile, mustBeSupportedImageType}

    % extractStars Optional Arguments
    extractOpts.DownsampleFactor (1,1) double {mustBeInteger, mustBeNonnegative} = 0
    extractOpts.HalfBox (1,1) double {mustBeInteger, mustBePositive} = 100
    extractOpts.PsfSigma (1,1) double {mustBePositive} = 1.0
    extractOpts.NoiseSigma (1,1) double {mustBeNonnegative} = 0.0
    extractOpts.PeakSignificance (1,1) double {mustBeNonnegative} = 0
    extractOpts.SaddleSignificance (1,1) double {mustBeNonnegative} = 0
    extractOpts.MaxObjectSize (1,1) double {mustBeInteger, mustBePositive} = 2000
    extractOpts.GlobalBackground (1,1) double = 0.0
    extractOpts.NoBackgroundSubtraction (1,1) logical = false
    extractOpts.OutputDirectory (1,:) char = ""
    extractOpts.MaxObjects (1,1) double {mustBeInteger, mustBeNonnegative} = 0
    extractOpts.Invert (1,1) logical = false

    % solveField Optional Arguments
    % Index selection
    solveOpts.IndexDirectory (1,:) string = astrometrySettings().IndexDirectory
    solveOpts.IndexFiles (1,:) string = astrometrySettings().IndexFiles
    solveOpts.InParallel (1,1) logical = astrometrySettings().InParallel
    solveOpts.IndexMemoryLimit (1,1) double {mustBePositive} = astrometrySettings().IndexMemoryLimit
    % Field scale
    solveOpts.ScaleLow (1,1) double {mustBeNonnegative} = 0
    solveOpts.ScaleHigh (1,1) double {mustBePositive} = Inf
    solveOpts.ScaleUnits (1,1) string {mustBeMember(solveOpts.ScaleUnits, ...
        ["degwidth", "arcminwidth", "arcsecperpix", "focalmm"])} = "degwidth"
    % Field position
    solveOpts.RA (1,1) double = NaN
    solveOpts.Dec (1,1) double = NaN
    solveOpts.Radius (1,1) double = NaN
    % Quad matching
    solveOpts.Parity (1,1) string {mustBeMember(solveOpts.Parity, ["both", "pos", "neg"])} = "both"
    solveOpts.Depth (:,2) double {mustBeInteger, mustBePositive} = zeros(0, 2)
    solveOpts.QuadSizeMin (1,1) double {mustBePositive} = 0.1
    solveOpts.QuadSizeMax (1,1) double {mustBePositive} = 1.0
    solveOpts.CodeTolerance (1,1) double {mustBePositive} = 0.01
    solveOpts.PixelError (1,1) double {mustBePositive} = 1.0
    % Verification
    solveOpts.VerifyUniformize (1,1) logical = true
    solveOpts.VerifyDedup (1,1) logical = true
    % Odds thresholds
    solveOpts.OddsToTuneUp (1,1) double {mustBePositive} = 1e6
    solveOpts.OddsToSolve (1,1) double {mustBePositive} = 1e9
    solveOpts.OddsToReject (1,1) double {mustBePositive} = 1e-100
    solveOpts.OddsToStopLooking (1,1) double {mustBePositive} = Inf
    % WCS fitting
    solveOpts.Tweak (1,1) logical = true
    solveOpts.TweakOrder (1,1) double {mustBeInteger, mustBePositive} = 2
    solveOpts.CrpixCenter (1,1) logical = false
    solveOpts.Crpix (1,2) double = [NaN NaN]
    % Output files
    solveOpts.WriteFiles (1,1) logical = true
    % Diagnostics
    solveOpts.Verbose (1,1) double {mustBeInteger, mustBeMember(solveOpts.Verbose, [0 1 2 3])} = 0

    % solveImage Optional Arguments
    opts.CreatePlots (1,1) logical = false
    opts.MatchAstrometrySort (1,1) logical = true
    opts.ConsoleOutput (1,1) logical = false
end

if opts.CreatePlots && ~solveOpts.WriteFiles
    error("solveImage:plotsNeedFiles", ...
        "CreatePlots requires WriteFiles: the plots are made from the solution files.");
end
if isempty(solveOpts.IndexDirectory) && isempty(solveOpts.IndexFiles)
    % Checked here too, so the stars are not extracted for nothing.
    error("solveImage:noIndexes", "No index files: give IndexDirectory or " + ...
        "IndexFiles, or save their folders once with astrometrySettings.");
end
tStart = tic();
if opts.ConsoleOutput
    fprintf("Reading input file 1 of 1: ""%s""...\n", imageFileName);
end

[imageFolder, imageName, imageExtension] = fileparts(imageFileName);
if extractOpts.OutputDirectory == ""
    extractOpts.OutputDirectory = char(imageFolder);
end
outputFolder = string(extractOpts.OutputDirectory);
% Clean up the intermediate files however this function exits; normally
% they are already gone by then (deleted right after solveField).
tempCleanup = onCleanup(@() deleteIntermediates(outputFolder, imageName, imageExtension));

% 1. Find the stars.
timing = struct("extract", 0, "solve", 0, "plots", 0, "total", 0);
extractArgs = namedargs2cell(extractOpts);
tStep = tic();
extraction = extractStars(imageFileName, extractArgs{:}, ...
    MatchAstrometrySort=opts.MatchAstrometrySort, ConsoleOutput=opts.ConsoleOutput);
timing.extract = toc(tStep);

% 2. Solve the star list.
solveArgs = namedargs2cell(solveOpts);
tStep = tic();
if opts.ConsoleOutput
    fprintf("Solving...\n");
end
solveResult = solveField(extraction.axyFileName, solveArgs{:}, ...
    MatchAstrometrySort=opts.MatchAstrometrySort, ConsoleOutput=opts.ConsoleOutput);
timing.solve = toc(tStep);

deleteIntermediates(outputFolder, imageName, imageExtension);

baseName = fullfile(outputFolder, imageName);
files = struct("axy", string(extraction.axyFileName), "wcs", "", "match", "", ...
    "rdls", "", "corr", "", "solved", "", "objsPlot", "", "indxPlot", "", "ngcPlot", "");
% False also when solveField could not write them (it has warned).
filesWritten = solveResult.solved && solveOpts.WriteFiles && isempty(solveResult.writeError);
if filesWritten
    for fileType = ["wcs", "match", "rdls", "corr", "solved"]
        files.(fileType) = baseName + "." + fileType;
    end
end

solution = [];
if solveResult.solved
    if filesWritten
        wcs = plotHelpers.readWcs(files.wcs);   % solve-field reads its .wcs back too
    else
        wcs = getSolutionSip(solveResult.mo);
        wcs.wcstan.imagew = extraction.imageWidth;
        wcs.wcstan.imageh = extraction.imageHeight;
    end
    solution = describeSolution(wcs);
end

% What solve-field's after_solved prints: from the .wcs file, so nothing
% if it was not written.
if opts.ConsoleOutput
    printSolution(imageFileName, solution, filesWritten);
end

% 3. Plot the solution.
objects = strings(0, 1);
tStep = tic();
if solveResult.solved && opts.CreatePlots
    if filesWritten
        [pngFileNames, objects] = createPlots(imageFileName, files.axy, WcsFile=files.wcs, ...
            RdlsFile=files.rdls, MatchFile=files.match, ConsoleOutput=opts.ConsoleOutput);
        files.objsPlot = pngFileNames.objsPlot;
        files.indxPlot = pngFileNames.indxPlot;
        files.ngcPlot = pngFileNames.ngcPlot;
    else
        warning("solveImage:plotsSkipped", ...
            "No plots were made: the plots are drawn from the solution files, which could not be written.");
    end
end
timing.plots = toc(tStep);
if opts.ConsoleOutput
    fprintf("\n"); % solve-field ends each input file with a blank line
end
timing.total = toc(tStart);

results = struct("solved", solveResult.solved, "solution", solution, "objects", objects, ...
    "extraction", extraction, "solve", solveResult, "files", files, "outputDirectory", outputFolder, ...
    "timing", timing);
end

function solution = describeSolution(wcs)
% describeSolution  The field center, size, rotation and parity.
%   solution = describeSolution(wcs) computes, from the TAN-SIP solution
%   wcs, the values solve-field prints after solving: the results.solution
%   struct described in the help above.
%
%   Port of what after_solved (solver/solve-field.c) computes, with
%   sip_get_radec_center, sip_get_field_size, sip_get_orientation and
%   the sign of the CD determinant (util/sip-utils.c, util/sip.c).
arcsecPerDeg = 3600;
arcsecPerArcmin = 60;
W = wcs.wcstan.imagew;
H = wcs.wcstan.imageh;
[solution.ra, solution.dec] = sipPixelToRadec(wcs, 0.5 + 0.5*W, 0.5 + 0.5*H);
cdMatrix = wcs.wcstan.cd;
solution.pixelScale = arcsecPerDeg*sqrt(abs(det(cdMatrix)));

% Width and height measured through the middle of the image.
minX = 0.5;
maxX = W + 0.5;
midX = (minX + maxX)/2;
minY = 0.5;
maxY = H + 0.5;
midY = (minY + maxY)/2;
[ra, dec] = sipPixelToRadec(wcs, [minX; midX; maxX], [midY; midY; midY]);
widthArcsec = arcsecBetween(ra(1), dec(1), ra(2), dec(2)) + arcsecBetween(ra(2), dec(2), ra(3), dec(3));
[ra, dec] = sipPixelToRadec(wcs, [midX; midX; midX], [minY; midY; maxY]);
heightArcsec = arcsecBetween(ra(1), dec(1), ra(2), dec(2)) + arcsecBetween(ra(2), dec(2), ra(3), dec(3));
if min(widthArcsec, heightArcsec) < arcsecPerArcmin
    solution.fieldWidth = widthArcsec;
    solution.fieldHeight = heightArcsec;
    solution.fieldUnits = "arcseconds";
elseif min(widthArcsec, heightArcsec) < arcsecPerDeg
    solution.fieldWidth = widthArcsec/arcsecPerArcmin;
    solution.fieldHeight = heightArcsec/arcsecPerArcmin;
    solution.fieldUnits = "arcminutes";
else
    solution.fieldWidth = widthArcsec/arcsecPerDeg;
    solution.fieldHeight = heightArcsec/arcsecPerDeg;
    solution.fieldUnits = "degrees";
end

% Up is this many degrees E of N (tan_get_orientation).
detCd = det(cdMatrix);
parity = 1.0;
if detCd < 0
    parity = -1.0;
end
cosTerm = parity*cdMatrix(1, 1) + cdMatrix(2, 2);
sinTerm = parity*cdMatrix(2, 1) - cdMatrix(1, 2);
solution.rotation = -rad2deg(atan2(sinTerm, cosTerm));
% A negative determinant is positive parity.
if detCd < 0
    solution.parity = "pos";
else
    solution.parity = "neg";
end
solution.wcs = wcs;
end

function printSolution(imageFileName, solution, filesWritten)
% printSolution  Print the solution as solve-field does after solving.
%   printSolution(imageFileName, solution, filesWritten) prints the
%   field center, size, rotation and parity, or "Did not solve" if no
%   .wcs file was written.
%
%   Port of the printing in after_solved (solver/solve-field.c).
fprintf("Field: %s\n", imageFileName);
if ~filesWritten
    fprintf("Did not solve (or no WCS file was written).\n");
    return
end
fprintf("Field center: (RA,Dec) = (%3.6f, %3.6f) deg.\n", solution.ra, solution.dec);
fprintf("Field center: (RA H:M:S, Dec D:M:S) = (%s, %s).\n", ...
    raToHmsString(solution.ra), decToDmsString(solution.dec));
fprintf("Field size: %g x %g %s\n", solution.fieldWidth, solution.fieldHeight, solution.fieldUnits);
fprintf("Field rotation angle: up is %g degrees E of N\n", solution.rotation);
fprintf("Field parity: %s\n", solution.parity);
end

function text = raToHmsString(ra)
% raToHmsString  Right ascension as "hh:mm:ss.sss".
%   text = raToHmsString(ra) formats ra, in degrees, as hours, minutes
%   and seconds.
%
%   Port of ra2hms and ra2hmsstring (util/starutil.c).
degPerHour = 15;
sexagesimalBase = 60;
ra = mod(ra, 360.0);
hours = ra/degPerHour;
h = floor(hours);
minutes = (hours - h)*sexagesimalBase;
m = floor(minutes);
seconds = (minutes - m)*sexagesimalBase;
[ss, ms, m, h] = roundSeconds(seconds, m, h);
text = sprintf("%02d:%02d:%02d.%03d", h, m, ss, ms);
end

function text = decToDmsString(dec)
% decToDmsString  Declination as "+dd:mm:ss.sss".
%   text = decToDmsString(dec) formats dec, in degrees, as signed
%   degrees, arcminutes and arcseconds.
%
%   Port of dec2dms and dec2dmsstring (util/starutil.c).
sexagesimalBase = 60;
signChar = "+";
if dec < 0
    signChar = "-";
end
dec = abs(dec);
d = floor(dec);
minutes = (dec - d)*sexagesimalBase;
m = floor(minutes);
seconds = (minutes - m)*sexagesimalBase;
[ss, ms, m, d] = roundSeconds(seconds, m, d);
text = sprintf("%s%02d:%02d:%02d.%03d", signChar, d, m, ss, ms);
end

function [ss, ms, m, top] = roundSeconds(seconds, m, top)
% roundSeconds  Round seconds to milliseconds, carrying upward.
%   [ss, ms, m, top] = roundSeconds(seconds, m, top) splits seconds into
%   whole seconds ss and milliseconds ms, carrying any overflow into the
%   minutes m and the hours or degrees top, as ra2hmsstring and
%   dec2dmsstring (util/starutil.c) do.
sexagesimalBase = 60;
msPerSecond = 1000;
ss = floor(seconds);
ms = round((seconds - ss)*msPerSecond);
if ms >= msPerSecond
    ss = ss + 1;
    ms = ms - msPerSecond;
end
if ss >= sexagesimalBase
    ss = ss - sexagesimalBase;
    m = m + 1;
end
if m >= sexagesimalBase
    m = m - sexagesimalBase;
    top = top + 1;
end
end

function arcsec = arcsecBetween(ra1, dec1, ra2, dec2)
% arcsecBetween  Angle between two sky positions, in arcseconds.
%   arcsec = arcsecBetween(ra1, dec1, ra2, dec2) is the angle between
%   (ra1, dec1) and (ra2, dec2), all in degrees.
%
%   Port of arcsec_between_radecdeg (util/starutil.c): the chord between
%   the two unit vectors, converted to an angle (distsq2rad:
%   2 asin(chord / 2)).
xyz1 = radecToXyz(ra1, dec1);
xyz2 = radecToXyz(ra2, dec2);
arcsecPerDeg = 3600;
arcsec = rad2deg(2*asin(norm(xyz1 - xyz2)/2))*arcsecPerDeg;
end

function deleteIntermediates(outputFolder, imageName, imageExtension)
% deleteIntermediates  Delete extractStars' grayscale copies of an image.
%   deleteIntermediates(outputFolder, imageName, imageExtension) deletes
%   "<image name>.pgm" and "<image name>.fits" from outputFolder if the
%   image is not a FITS image; they are not needed once solveField has
%   run. A FITS input is the image itself and is never deleted.
if ~any(strcmpi(imageExtension, [".fits", ".fit", ".fts"]))
    for fileType = [".pgm", ".fits"]
        intermediate = fullfile(outputFolder, imageName + fileType);
        if isfile(intermediate)
            delete(intermediate);
        end
    end
end
end

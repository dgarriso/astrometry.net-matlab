function results = extractStars(imageFileName, opts)
% extractStars  Find the stars in an image and write them to a .axy file.
%
%   extractStars is the MATLAB port of the star-extraction stage of
%   astrometry.net: the "simplexy" star finder run by astrometry.net's
%   image2xy tool, followed by the clean-up that astrometry.net's
%   solve-field applies to its result. It:
%     1. Reads the image. A JPEG, PNG, TIFF or camera raw image is
%        converted to grayscale exactly as solve-field converts it; a
%        FITS image is read directly.
%     2. If DownsampleFactor is more than 1, smooths the image and
%        downsamples it by that factor.
%     3. Finds the stars: subtracts the sky background (unless
%        NoBackgroundSubtraction is true), smooths with the
%        point-spread function, estimates the noise, marks the
%        significant pixels, groups them into objects, splits each
%        object into its peaks, and measures each peak's position,
%        flux and background. If no stars are found, the image is
%        downsampled by a further 2 and searched again, up to 3 times.
%     4. Scales the positions back to full-resolution pixels.
%     5. Removes lines of false sources (satellite trails, bad
%        columns), sorts the stars brightest first, spreads them
%        evenly over the field, and keeps the first MaxObjects.
%     6. Writes the star list to "<image name>.axy", the file
%        solveField reads.
%   For a JPEG, PNG, TIFF or raw image it also writes the grayscale
%   "<image name>.pgm" and "<image name>.fits" that solve-field makes;
%   solveImage deletes them when it has finished.
%
%   Syntax
%     results = extractStars(imageFileName)
%     results = extractStars(imageFileName, Name=Value)
%
%   results = extractStars(imageFileName) finds the stars in the image
%   and writes "<image name>.axy" next to it.
%
%   results = extractStars(imageFileName, Name=Value) also sets any of
%   the optional arguments below.
%
%   Example
%     r = extractStars("astroImages/image.jpg", ...
%         OutputDirectory=tempdir, ConsoleOutput=true);
%
%   Input Arguments
%     imageFileName - Image to search
%       string scalar | character vector
%       Path to a JPEG (.jpg, .jpeg), PNG (.png), TIFF (.tif, .tiff),
%       FITS (.fits, .fit, .fts) or camera raw (.cr2, .cr3, .nef, .nrw,
%       .arw, .raf, .orf, .rw2, .pef, .dng) image. Required.
%         - JPEG, PNG and TIFF: converted to grayscale as solve-field
%           converts them (imageToPnm, then netpbm's ppmtopgm formula).
%           An 8-bit image stays 8-bit; a 16-bit PNG keeps its 16 bits.
%           A 16-bit TIFF keeps only 8 bits of precision, as in
%           solve-field, whose tifftopnm reads it through libtiff's
%           8-bit interface. For a TIFF, the first page is used and its
%           Orientation tag applied. Floating-point, signed, 32-bit,
%           gray-with-alpha and CMYK TIFFs are rejected.
%         - Camera raw: read with rawread and converted as solve-field
%           converts it with "dcraw -4" (readCameraRaw: 16-bit linear
%           sRGB with dcraw's AHD demosaicing), then to grayscale as
%           above. Only Bayer sensors are supported (not Fujifilm
%           X-Trans or Sigma Foveon).
%         - FITS: the first image plane of the primary HDU is used, with
%           BZERO and BSCALE applied, as astrometry.net's image2xy reads
%           it.
%
%   Name-Value Arguments: most often used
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
%     OutputDirectory - Folder for the output files
%       "" (default) | string scalar | character vector
%       The .axy, and for a JPEG, PNG, TIFF or raw image the .pgm and
%       .fits, go here. Created if it does not exist. "" means the
%       image's own folder. solveField writes its output next to the
%       .axy, so this also decides where those files go.
%     MaxObjects - The maximum number of objects to keep
%       0 (default, keep all) | nonnegative integer
%       Keeps the first MaxObjects of the sorted, spread-out star list.
%     Invert - Negate the image before finding stars
%       false (default) | true
%       For black-on-white images.
%     ConsoleOutput - Print what astrometry.net's solve-field prints
%       false (default, print nothing) | true
%       true prints the extraction lines astrometry.net's solve-field
%       prints at its default log level: "Extracting sources...",
%       "Downsampling by N..." and "simplexy: found N sources.".
%
%   Name-Value Arguments: star detection
%     HalfBox - Half-size of the background-estimate box
%       100 (default) | positive integer
%       In pixels of the downsampled image. Written to the .axy header as
%       "HALFBOX". The 8-bit method (see DownsampleFactor) reduces it to
%       fit an image smaller than 2*HalfBox+1 pixels, as astrometry.net
%       does.
%     PsfSigma - Width of the assumed Gaussian point-spread function
%       1.0 (default) | positive scalar
%       A standard deviation (sigma) in pixels of the downsampled image,
%       not a FWHM.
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
%       In pixels of the downsampled image.
%     GlobalBackground - Fixed global background level
%       0 (default) | scalar
%       In image pixel units. Added to the detection limit and moved from
%       each star's flux to its background. A nonzero value also turns
%       off the median background subtraction, as NoBackgroundSubtraction
%       does.
%     NoBackgroundSubtraction - Skip the median background subtraction
%       false (default) | true
%       true finds the stars in the image as it is, for an image whose
%       background is already near zero. Each star's flux is then its
%       pixel value, and its background is 0 (or GlobalBackground).
%
%   Name-Value Arguments: other
%     MatchAstrometrySort - Reproduce astrometry.net 0.97's sort order
%       true (default) | false
%       true sorts with astrometrySortOrder, which puts tied values in the
%       same order as astrometry.net 0.97 does; false uses MATLAB's stable
%       sort (the tie order of glibc and of astrometry.net 0.78). Ties are
%       rare in practice.
%
%   Output Arguments
%     results - The stars found
%       struct with these fields, one element per star in the .axy
%       order (brightest and most spread out first):
%       xcen, ycen    Star positions, column vectors, in full-resolution
%                     FITS pixel coordinates: the center of the
%                     lower-left pixel is (1, 1).
%       flux          Background-subtracted brightness of each star, in
%                     image pixel units.
%       background    Sky background at each star, in image pixel
%                     units.
%       imageWidth, imageHeight
%                     Size of the input image, in pixels.
%       sigma         Noise level used, in image pixel units: NoiseSigma
%                     if given, otherwise the estimate.
%       axyFileName   Path of the .axy file written, a string. Its
%                     "SOURCES" table holds X, Y, FLUX and BACKGROUND,
%                     and its header the image size and the settings
%                     used, as astrometry.net's solve-field writes
%                     them.
%
%   Errors
%     extractStars:fitsConversionOverflow  A FITS pixel value is too
%         large for single precision, or, for an 8-bit FITS image with
%         DownsampleFactor 0, is not an integer from 0 to 255.
%         astrometry.net's image2xy cannot read the image either (except
%         a non-integer 8-bit value, which this port does not support).
%     imageToPnm:unsupportedTiff  The TIFF is of a kind solve-field
%         cannot read either, or that is not supported: floating-point
%         or signed samples, samples other than 1, 8 or 16 bits, gray
%         with alpha, or CMYK.
%     imageToPnm:unsupportedRaw  The raw file is not from a Bayer sensor
%         (Fujifilm X-Trans, Sigma Foveon, monochrome or four-color), or
%         its pixels are not square.
%     Argument validation errors (the file must exist and be a JPEG,
%     PNG, TIFF, FITS or camera raw image), and errors from reading the
%     image, are passed through unchanged.
%
%   Algorithm
%     All of Part 2 of PlateSolvingAlgorithm.md, Star Extraction:
%       - 2.1 Downsampling: the local function downsampleImage
%       - 2.2 Background estimation: estimateSkyBackground, or the
%         local function slidingMedian for an 8-bit image with
%         DownsampleFactor 0
%       - 2.3 Noise estimation: estimateNoiseSigma
%       - 2.4 Thresholding: makeDetectionMask
%       - 2.5 Connected components: labelObjects
%       - 2.6 Deblending: findObjectPeaks and findPeaksInObject
%       - 2.7 Centroiding: refinePeak3x3
%       - 2.8 Flux measurement and the final list: removeLines and the
%         local functions sortByBrightness, spreadSourcesSpatially and
%         keepFirstSources
%       - 2.9 Data produced: the .axy file
%
%   Porting Notes
%     Ports the following from astrometry.net 0.97:
%       - image2xy_run (util/image2xy.c)
%       - simplexy_run (util/simplexy.c)
%       - image2xy_files (solver/image2xy-files.c)
%       - the extraction half of augment_xylist
%         (solver/augment-xylist.c)
%       - removelines (util/removelines.py)
%       - resort_xylist (solver/resort-xylist.c)
%       - uniformize (util/uniformize.py)
%       - cut_table (solver/cut-table.c)
%
%     The ported code attempts to create .axy files that are
%     bit-identical to those created by astrometry.net's solve-field.
%     To get there, every value the C code holds as a float is rounded
%     to single precision at the same point, and a color JPEG, PNG or
%     TIFF is converted to grayscale with netpbm ppmtopgm's formula, not
%     rgb2gray's. One difference: a TIFF with Orientation 5 to 8 (turned
%     by 90 degrees) is rotated correctly, where solve-field's tifftopnm
%     returns a mirrored, zero-padded square crop of it. A camera raw
%     image is converted by a port of dcraw 9.28 (readCameraRaw); for a
%     camera whose saturation level dcraw does not keep in its table, the
%     level comes from LibRaw and can differ from dcraw's.
%
%     An 8-bit image with DownsampleFactor 0 takes simplexy's 8-bit path,
%     as in solve-field with no --downsample: PeakSignificance and
%     SaddleSignificance default to 4 and 2, Invert takes 255 - x, and
%     the background is an exact sliding median. astrometry.net computes
%     it with ctmf (util/ctmf.c, GPL-licensed), which is not ported: the
%     local function slidingMedian is written from the published
%     algorithms and gives the same result. It is slower than ctmf:
%     about 0.6 s for a 4-megapixel image and 7 s for a 12-megapixel
%     image with a steep background, where ctmf takes 0.3 s. Its
%     integer-typed smoothing, noise and peak functions behave exactly as
%     the float ones on integer pixels, so the same functions are used.
%
%     Fixed, as image2xy fixes them:
%       - at most 1000 peaks per object
%       - at most 100000 peaks in all (astrometry.net 0.97's limit;
%         0.78's was 10000)
%       - a minimum peak separation of 1 pixel
%       - 3 retries, each at a further downsample of 2
%       - 10 bins for spreading the stars over the field
%
%     Each name-value argument and the option of astrometry.net's
%     solve-field or image2xy that does the same. A dash means there is
%     none; "(false)" marks an option that does what false does.
%
%     MATLAB Name-Value        astrometry.net               astrometry.net
%     Argument                 solve-field option           image2xy option
%     -----------------------  ---------------------------  ---------------
%     DownsampleFactor         -z, --downsample             -d
%     OutputDirectory          -D, --dir                    -
%     MaxObjects               --objs                       -
%     Invert                   --invert                     -
%     ConsoleOutput            -                            -
%     HalfBox                  -                            -s
%     PsfSigma                 -                            -w
%     NoiseSigma               --sigma                      -g
%     PeakSignificance         --nsigma                     -p
%     SaddleSignificance       -                            -a
%     MaxObjectSize            -                            -m
%     GlobalBackground         -                            -G
%     NoBackgroundSubtraction  --no-background-subtraction  -b
%     MatchAstrometrySort      -                            -
%
%     Extraction options of astrometry.net's solve-field that are not
%     supported:
%       - --use-source-extractor, --source-extractor-config and
%         --source-extractor-path
%       - --no-remove-lines, --uniformize, --resort and --xscale
%       - --fits-image (the file extension decides) and --extension (the
%         primary HDU is always read)
%       - --pnm, --force-ppm, --keep-xylist and --dont-augment
%
%     Options of astrometry.net's image2xy that are not supported:
%       - -e (FITS extension) and -P (image plane): the first plane of the
%         primary HDU is always read
%       - -o (output file name) and -O (overwrite): the .axy is always
%         named after the image, and overwritten
%       - -D (retries at further downsamples of 2): fixed at 3, as
%         solve-field sets it. (-H, downsample by 2, is
%         DownsampleFactor=2.)
%       - -L (Lanczos order) and -8 (no special case for 8-bit images)
%       - -S, -B, -U, -M and -C (save the intermediate images)
%       - -v (verbose)
%
%   See also solveImage, solveField, writeAxy, astrometrySortOrder.

arguments
    imageFileName (1,:) char {mustBeFile, mustBeSupportedImageType}
    opts.DownsampleFactor (1,1) double {mustBeInteger, mustBeNonnegative} = 0
    opts.HalfBox (1,1) double {mustBeInteger, mustBePositive} = 100
    opts.PsfSigma (1,1) double {mustBePositive} = 1.0
    opts.NoiseSigma (1,1) double {mustBeNonnegative} = 0.0
    opts.PeakSignificance (1,1) double {mustBeNonnegative} = 0
    opts.SaddleSignificance (1,1) double {mustBeNonnegative} = 0
    opts.MaxObjectSize (1,1) double {mustBeInteger, mustBePositive} = 2000
    opts.GlobalBackground (1,1) double = 0.0
    opts.NoBackgroundSubtraction (1,1) logical = false
    opts.OutputDirectory (1,:) char = ""
    opts.MaxObjects (1,1) double {mustBeInteger, mustBeNonnegative} = 0
    opts.Invert (1,1) logical = false
    opts.MatchAstrometrySort (1,1) logical = true
    opts.ConsoleOutput (1,1) logical = false
end

% Short names for the options, used throughout below.
downsample = opts.DownsampleFactor;
halfBox = opts.HalfBox;
psfSigma = opts.PsfSigma;
noiseSigma = opts.NoiseSigma;
peakSigmas = opts.PeakSignificance;
saddleSigmas = opts.SaddleSignificance;
maxObjectSize = opts.MaxObjectSize;
globalBackground = opts.GlobalBackground;
% simplexy's nobgsub: solve-field's --no-background-subtraction, or
% image2xy's -G, which sets globalbg and nobgsub together.
subtractBackground = ~opts.NoBackgroundSubtraction && globalBackground == 0;

% simplexy settings that image2xy fixes too (see Porting Notes).
handleEdges = true;
minSeparation = 1.0;
maxPerObject = 1000;
maxPeaks = 100000;
maxObjects = opts.MaxObjects;

% The output files are named after the image: "<image name>.axy", and
% for any other image than FITS "<image name>.pgm" and "<image name>.fits".
[imageFolder, imageName, extension] = fileparts(imageFileName);
outputFolder = imageFolder;
if ~isempty(opts.OutputDirectory)
    outputFolder = opts.OutputDirectory;
    if ~isfolder(outputFolder)
        mkdir(outputFolder);
    end
end
baseFileName = fullfile(outputFolder, imageName);

if isFitsExtension(extension)
    % FITS input: read the pixels directly -- no 8-bit conversion, and no
    % intermediate .pgm/.fits files (the input already is the FITS image
    % image2xy reads).
    [fitsImage, is8Bit] = readFitsFirstPlane(imageFileName);
    oldH = size(fitsImage, 1);
    oldW = size(fitsImage, 2);
else
    % Convert the image to grayscale exactly as solve-field does: its
    % image2pnm decodes to a PPM (color), PGM (gray) or PBM (1-bit)
    % (imageToPnm), and augment-xylist pipes a PPM through netpbm's
    % ppmtopgm, and a PBM through pbmtopgm 3 3, before an-pnmtofits.
    % ppmtopgm (netpbm 11.10) converts 8-bit color with integer tables,
    % gray = (77*R + 150*G + 29*B + 128) >> 8, and deeper color with
    % (pixval)(0.2989*R + 0.5866*G + 0.1145*B + 0.5). The rounded
    % 0.2989/0.5870/0.1140 formula of rgb2gray and imwrite makes about
    % 2.4% of the pixels of a color JPEG 1 lower than solve-field's.
    % pbmtopgm 3 3 counts the white pixels in each pixel's 3x3
    % neighborhood (maxval 9); at the edges, where the neighborhood is
    % clipped, it scales the count to 9 and truncates.
    pgmFileName = baseFileName + ".pgm";
    pnmImage = imageToPnm(imageFileName);
    if islogical(pnmImage)
        whiteCount = conv2(double(pnmImage), ones(3), "same");
        windowArea = conv2(ones(size(pnmImage)), ones(3), "same");
        grayImage = uint8(floor(whiteCount*9./windowArea));
    elseif size(pnmImage, 3) == 3
        rgb = double(pnmImage);
        if isa(pnmImage, "uint8")
            grayImage = uint8(floor((77*rgb(:, :, 1) + 150*rgb(:, :, 2) + ...
                29*rgb(:, :, 3) + 128)/256));
        else
            grayImage = cast(fix(0.2989*rgb(:, :, 1) + 0.5866*rgb(:, :, 2) + ...
                0.1145*rgb(:, :, 3) + 0.5), class(pnmImage));
        end
    else
        grayImage = pnmImage;
    end
    imwrite(grayImage, pgmFileName);

    oldH = size(grayImage, 1);
    oldW = size(grayImage, 2);

    % Write the image out as a fits file. Both intermediate files are
    % written for parity with solve-field, but not read back: the .pgm
    % and .fits round trips of integer pixels are lossless, so the
    % in-memory image is used directly (saves 2-3 s on very large images).
    fitsFileName = baseFileName + ".fits";
    if isa(grayImage, "uint8")
        fitswrite(grayImage, fitsFileName);
    else
        writeUint16Fits(grayImage, fitsFileName);
    end
    fitsImage = double(grayImage);
    is8Bit = isa(grayImage, "uint8");  % an-pnmtofits: BITPIX = 8 if maxval <= 255
end

% image2xy_files reads an 8-bit image given no downsample ("bitpix == 8
% && do_u8 && !downsample") as 8-bit for simplexy's u8 path: its own
% defaults (simplexy_fill_in_defaults_u8), its own invert and the ctmf
% median filter. Every other image is read as float. A retry after no
% peaks downsamples the image and goes on in float, with the defaults
% already filled in.
use8BitPath = is8Bit && downsample == 0;
% The 8-bit read is TBYTE, and CFITSIO flags a BZERO/BSCALE-scaled value
% outside 0-255 as an overflow; a non-integer one is not supported here.
if use8BitPath && any(fitsImage(:) < 0 | fitsImage(:) > 255 | fitsImage(:) ~= round(fitsImage(:)))
    error("extractStars:fitsConversionOverflow", ...
        "8-bit FITS pixel values in ""%s"" are not integers from 0 to 255 " + ...
        "after BZERO/BSCALE; read with no downsample, they need to be.", imageFileName);
end
if use8BitPath
    defaultPeakSigmas = 4.0;  % SIMPLEXY_U8_DEFAULT_PLIM
    defaultSaddleSigmas = 2.0;  % SIMPLEXY_U8_DEFAULT_SADDLE
else
    defaultPeakSigmas = 8.0;  % SIMPLEXY_DEFAULT_PLIM
    defaultSaddleSigmas = 5.0;  % SIMPLEXY_DEFAULT_SADDLE
end
if peakSigmas == 0
    peakSigmas = defaultPeakSigmas;
end
if saddleSigmas == 0
    saddleSigmas = defaultSaddleSigmas;
end
% image2xy_run: "S = downsample ? downsample : 1"
downsample = max(downsample, 1);

% findObjectPeaks' fixed settings (dallpeaks' arguments other than the
% image, the objects and the noise level, which is estimated per attempt)
peakOpts = struct("psfSigma", psfSigma, "minSeparation", minSeparation, ...
    "saddleSigmas", saddleSigmas, "maxPerObject", maxPerObject, "maxPeaks", maxPeaks, ...
    "maxObjectSize", maxObjectSize, "matchAstrometrySort", opts.MatchAstrometrySort);

if opts.ConsoleOutput
    fprintf("Extracting sources...\n");
end

% Steps 1 and 2 turn the image into a list of star positions, as
% astrometry.net's image2xy_run (util/image2xy.c) does:
%   1. Smooth the image with a Gaussian and downsample it.
%   2. Find the x/y position of each star.

% 1. Smooth the image with a Gaussian and downsample it, in three steps,
%    as astrometry.net's "rebin" (util/image2xy.c) does:
%      a. Smooth with a Gaussian.
%      b. Compute the size of the downsampled image.
%      c. Average each (downsample x downsample) block into one pixel.

% image2xy_run only rebins when "downsample && downsample > 1": with no
% --downsample (or --downsample 1) the image goes to simplexy as read,
% with no smoothing either, so the new size is the input size.
if downsample > 1
    if opts.ConsoleOutput
        fprintf("Downsampling by %d...\n", downsample);
    end
    % 1-a. Smooth the image with a Gaussian.
    %      astrometry.net's "dsmooth2" (util/dsmooth.inc)
    smoothImage = gaussianSmooth(fitsImage, downsample);

    % 1-b. Compute the size of the downsampled image.
    %      astrometry.net's "get_output_image_size" (util/mathutil.c)
    [newW, newH] = getOutputImageSize(oldW, oldH, downsample, handleEdges);

    % 1-c. Average each downsample x downsample block into one pixel.
    %      astrometry.net's "average_image_f" (util/mathutil.c)
    downsampled = downsampleImage(smoothImage, downsample, handleEdges);
else
    newW = oldW;
    newH = oldH;
    downsampled = fitsImage;
end

% 2. Find the x/y position of each star, in eight steps, as
%    astrometry.net's simplexy_run (util/simplexy.c) does:
%      a. Subtract the sky background, estimated by median filtering.
%      b. Smooth with the Gaussian point-spread function (PSF).
%      c. Estimate the noise level.
%      d. Compute the detection limit for significant pixels.
%      e. Mark the significant pixels in a binary mask.
%      f. Group the marked pixels into connected objects.
%      g. Find the peaks within each object.
%      h. Read the flux and background at each peak.

% If simplexy finds no peaks at all, image2xy_run rebins the
% already-downsampled image by a further factor of 2 and runs simplexy
% again, up to 3 times (the "MAGIC 3" downsample_as_required count that
% augment-xylist.c passes to image2xy_files). The noise sigma estimated
% on the first pass is kept for the retries (simplexy only estimates it
% while it is still 0), as the C code's reused simplexy_t does.
nRetriesLeft = 3;
while true

    % --invert: simplexy_run inverts its working image in place at the
    % start of every pass, negating a float image and taking 255 - x of
    % an 8-bit one, and everything below reads the inverted image. A
    % retry rebins that already-inverted image and the next (float) pass
    % negates it again, so a retry from a float image searches the
    % un-inverted image. That is the C code's own behavior, reproduced
    % here by inverting downsampled in place on each pass.
    if opts.Invert && use8BitPath
        downsampled = 255 - downsampled;
    elseif opts.Invert
        downsampled = -downsampled;
    end

    % 2-a. Subtract the sky background, estimated by median filtering.
    %      astrometry.net's "dmedsmooth" (util/dmedsmooth.c), or for an
    %      8-bit image an exact sliding median (what "ctmf" computes)
    if subtractBackground && use8BitPath
        % simplexy shrinks halfbox (for good) to fit a small image.
        if min(newW, newH) < 2*halfBox + 1
            halfBox = floor((min(newW, newH) - 1)/2);
        end
        skyImage = slidingMedian(downsampled, halfBox);
        % int16 in C: 8-bit pixel minus 8-bit median, exact here too
        skySubtracted = downsampled - skyImage;
    elseif subtractBackground
        skyImage = estimateSkyBackground(downsampled, newH, newW, halfBox);
        % float32 subtraction, as simplexy's bgsub image (float) holds it
        skySubtracted = double(single(downsampled) - single(skyImage));
    else
        % nobgsub: simplexy's bgsub is the image itself (or, for an
        % 8-bit image, an int16 copy holding the same values).
        skySubtracted = downsampled;
    end

    % 2-b. Smooth with the Gaussian point-spread function (PSF).
    %      astrometry.net's "dsmooth2" (util/dsmooth.inc)
    if (psfSigma > 0.0)
        smoothed = gaussianSmooth(skySubtracted, psfSigma);
    else
        smoothed = skySubtracted;
    end

    % 2-c. Estimate the noise level (of the unsmoothed image).
    %      astrometry.net's "dsigma" (util/dsigma.inc)
    spacing = 5;
    gridSize = 0;
    if (noiseSigma == 0.0)
        noiseSigma = estimateNoiseSigma(downsampled, spacing, gridSize);
    end

    % 2-d. Compute the detection limit for significant pixels, as
    %      simplexy_run does: in double, stored in a float.
    limit = double(single((noiseSigma/(2.0*sqrt(pi)*psfSigma))*peakSigmas));
    if (globalBackground ~= 0.0)
        limit = double(single(limit) + single(globalBackground));
    end

    % 2-e. Mark the significant pixels in a binary mask.
    %      astrometry.net's "dmask" (util/dobjects.c)
    maskImage = makeDetectionMask(smoothed, limit, psfSigma);

    % 2-f. Group the marked pixels into connected objects.
    %      astrometry.net's "dfind2_u8" (util/dobjects.c)
    labelImage = labelObjects(maskImage);

    % 2-g. Find the peaks within each object.
    %      astrometry.net's "dallpeaks" (util/dallpeaks.inc)
    [nPeaks, starX, starY] = findObjectPeaks(skySubtracted, labelImage, noiseSigma, peakOpts);
    if opts.ConsoleOutput
        fprintf("simplexy: found %d sources.\n", nPeaks);
    end

    % 2-h. Read the flux and background at each peak, as simplexy_run
    %      does: round each (sub-pixel) peak position to the nearest
    %      pixel, then take the flux from the background-subtracted image
    %      ("bgsub", here skySubtracted) and the background as the
    %      original image ("s->image", here downsampled) minus the flux.
    %      The PSF-smoothed image is used only for the mask.
    pixelX = round(starX);
    pixelY = round(starY);
    peakIndex = sub2ind(size(skySubtracted), pixelY, pixelX);
    % simplexy, in float32 and in this order: flux = bgsub[peak];
    % background = image[peak] - flux; flux -= globalbg;
    % background += globalbg.
    flux = single(skySubtracted(peakIndex));
    background = single(downsampled(peakIndex)) - flux;
    flux = double(flux - single(globalBackground));
    background = double(background + single(globalBackground));

    if nPeaks > 0 || nRetriesLeft == 0
        break
    end
    if opts.ConsoleOutput
        fprintf("Downsampling by 2...\n");
    end
    [newW, newH] = getOutputImageSize(newW, newH, 2, handleEdges);
    downsampled = downsampleImage(gaussianSmooth(downsampled, 2), 2, handleEdges);
    downsample = downsample*2;
    nRetriesLeft = nRetriesLeft - 1;
    use8BitPath = false;  % image2xy_run's upconvert to float
end

% 3. Scale the peak positions from the downsampled image back to the
%    full-resolution image, in the FITS convention (the center of the
%    lower-left pixel is (1,1)), as image2xy_run does with
%    "(x[jj] + 0.5) * S + 0.5", where x[jj] is a 0-based pixel
%    coordinate. findObjectPeaks returns 1-based MATLAB indices, so they
%    are shifted back to 0-based ("starX - 1") before the C formula is
%    applied. Without that shift every position is off by the downsample
%    factor, without changing which stars are found.
starX = ((starX - 1) + 0.5)*downsample + 0.5;
starY = ((starY - 1) + 0.5)*downsample + 0.5;

% 4. Remove lines of false sources (satellite trails, hot-pixel columns)
%    from the full-resolution list, as augment-xylist.c does to image2xy's
%    output before sorting, uniformizing and cutting it.
%    astrometry.net's "removelines" (util/removelines.py)
keep = removeLines(starX, starY);
starX = starX(keep);
starY = starY(keep);
flux = flux(keep);
background = background(keep);

% 5. Sort by brightness: interleave a sort by FLUX with a sort by
%    non-background-subtracted flux (FLUX+BACKGROUND), so the brightest
%    sources (by either measure) come first. augment-xylist.c never sets
%    axy->sort_ascending, so the sort is always brightest first.
%    astrometry.net's "resort_xylist" (solver/resort-xylist.c)
order = sortByBrightness(flux, background, opts.MatchAstrometrySort);
starX = starX(order);
starY = starY(order);
flux = flux(order);
background = background(order);

% 6. Uniformize: reorder the brightness-sorted list so that bright
%    sources spread across the field come before a second star from any
%    one dense cluster, rather than letting one cluster fill the front of
%    the list. augment-xylist.c passes axy->uniformize (10 unless
%    solve-field's --uniformize sets it) as "-n".
%    astrometry.net's "uniformize" (util/uniformize.py)
uniformizeBins = 10;
order = spreadSourcesSpatially(starX, starY, uniformizeBins);
starX = starX(order);
starY = starY(order);
flux = flux(order);
background = background(order);
nPeaks = numel(starX);

% 7. Cut: keep at most maxObjects sources, the first ones in the list.
%    Only when MaxObjects > 0, as augment-xylist.c calls cut_table only
%    "if (axy->cutobjs)".
%    astrometry.net's "cut_table" (solver/cut-table.c)
if maxObjects > 0
    order = keepFirstSources(nPeaks, maxObjects);
    starX = starX(order);
    starY = starY(order);
    flux = flux(order);
    background = background(order);
end

% 8. Write the source list to a .axy file (a FITS primary header and a
%    "SOURCES" binary table), as augment-xylist.c's last step does.
%    astrometry.net's "augment_xylist" (solver/augment-xylist.c)
axyFileName = baseFileName + ".axy";
axyParams.W = oldW;
axyParams.H = oldH;
axyParams.sigma = noiseSigma;
axyParams.dpsf = psfSigma;
axyParams.plim = peakSigmas;
axyParams.dlim = minSeparation;
axyParams.saddle = saddleSigmas;
axyParams.maxper = maxPerObject;
axyParams.maxnpeaks = maxPeaks;
axyParams.maxsize = maxObjectSize;
axyParams.halfbox = halfBox;
writeAxy(axyFileName, starX, starY, flux, background, axyParams);

% Assemble the return struct (see Output, above).
results.xcen = starX;
results.ycen = starY;
results.flux = flux;
results.background = background;
results.imageWidth = oldW;
results.imageHeight = oldH;
results.sigma = noiseSigma;
results.axyFileName = axyFileName;

end

function writeUint16Fits(image, fileName)
% writeUint16Fits  Write a uint16 image as an-pnmtofits writes a 16-bit
%   PGM: BITPIX = 16 with BZERO = 32768. fitswrite does not take uint16.
if isfile(fileName)
    delete(fileName);
end
uint16Zero = 32768;
fptr = matlab.io.fits.createFile(fileName);
closer = onCleanup(@() closeFitsIfOpen(fptr)); % closes only after an error
matlab.io.fits.createImg(fptr, "short_img", size(image));
matlab.io.fits.writeKey(fptr, "BZERO", uint16Zero, "Number that has been subtracted from pixel values");
matlab.io.fits.setBscale(fptr, 1, uint16Zero);
matlab.io.fits.writeImg(fptr, image);
matlab.io.fits.closeFile(fptr);
end

function tf = isFitsExtension(extension)
% isFitsExtension  True for a FITS file extension.
%   tf = isFitsExtension(extension) is true if extension (such as
%   ".fits", with the dot) is .fits, .fit or .fts, in any case.
tf = any(strcmpi(extension, [".fits", ".fit", ".fts"]));
end

function [pixels, is8Bit] = readFitsFirstPlane(fileName)
% readFitsFirstPlane  Read a FITS image as image2xy reads it.
%   [pixels, is8Bit] = readFitsFirstPlane(fileName) returns the first
%   image plane of the primary HDU of the FITS file fileName, as a double
%   matrix holding single-precision values, and whether its BITPIX is 8.
%
%   Port of image2xy_files (solver/image2xy-files.c) with solve-field's
%   default arguments: the primary HDU only (extension 1 in CFITSIO
%   numbering), the first plane only if NAXIS=3, read via
%   fits_read_pix(..., TFLOAT, ..., nulval=NULL, ...).
%
% That TFLOAT read applies BZERO/BSCALE (in double precision) and rounds
% the result to single precision; with nulval=NULL, CFITSIO does no
% null-value checking, so integer pixels equal to the BLANK keyword are
% scaled like any other value, and float NaN/Inf pixels pass through
% unchanged. matlab.io.fits.readImg matches this -- it applies
% BZERO/BSCALE and never substitutes NaN for BLANK -- whereas fitsread
% does substitute NaN for BLANK pixels, and fitsread(...,"raw") can fail
% outright with a CFITSIO overflow error on unsigned 16-bit
% (BZERO=32768) images, so neither fitsread form is usable here.
%
% Returned as double (holding single-precision values), the class the
% rest of this pipeline works in.
import matlab.io.fits.*
fptr = openFile(fileName);
closer = onCleanup(@() closeFile(fptr));
movAbsHDU(fptr, 1);
fitsSize = getImgSize(fptr);
is8Bit = getImgType(fptr) == "BYTE_IMG";
if numel(fitsSize) >= 3
    firstPixel = ones(1, numel(fitsSize));
    lastPixel = [fitsSize(1:2), ones(1, numel(fitsSize) - 2)];
    pixels = readImg(fptr, firstPixel, lastPixel);
else
    pixels = readImg(fptr);
end
% CFITSIO's double-to-float conversion flags any value outside the float
% range -- including +/-Inf, but not NaN, since both of its comparisons
% are false for NaN -- as a "datatype conversion overflow" (status 412),
% and image2xy_files then fails with "Failed to read image pixels".
% readImg only returns double for BITPIX=-64 or BSCALE-scaled integer
% data; single (BITPIX=-32) data is never converted, so its Inf pixels
% pass through, as they do in CFITSIO.
if isa(pixels, "double") && any(abs(pixels(:)) > realmax("single"))
    error("extractStars:fitsConversionOverflow", ...
        "FITS pixel values in ""%s"" overflow single precision " + ...
        "(CFITSIO datatype conversion overflow); real image2xy " + ...
        "cannot read this image either.", fileName);
end
pixels = double(single(pixels));
end

function background = slidingMedian(image, halfBox)
% slidingMedian  Median of each pixel's (2*halfBox+1)-square neighborhood.
%   background = slidingMedian(image, halfBox) returns, for every
%   pixel of the 8-bit image (a double matrix of integers from 0 to 255),
%   the median of the square window of half-width halfBox around it, with
%   the image extended by repeating its edge pixels.
%
%   Written from the published algorithms, not from any implementation:
%     - one histogram per image column, slid down one row at a time, the
%       window's histogram being the sum of 2*halfBox+1 of them
%       (S. Perreault and P. Hebert, "Median Filtering in Constant Time",
%       IEEE Trans. Image Processing 16(9), 2007)
%     - the median kept from one window to the next along with the count
%       of window pixels below it, and moved up or down a level at a time
%       until it is the median again (T. S. Huang, G. J. Yang and
%       G. Y. Tang, "A Fast Two-Dimensional Median Filtering Algorithm",
%       IEEE Trans. ASSP 27(1), 1979)
%   Each step handles every column of an output row at once. Counts are
%   single, exact below 2^24.
window = 2*halfBox + 1;
medianRank = 2*halfBox*halfBox + 2*halfBox;  % median: smallest v with count(<= v) > medianRank
[nRows, nCols] = size(image);
rowIdx = [ones(1, halfBox), 1:nRows, nRows*ones(1, halfBox)];
colIdx = [ones(1, halfBox), 1:nCols, nCols*ones(1, halfBox)];
% Transposed, so each padded image row is a contiguous column.
paddedT = image(rowIdx, colIdx)';
nPad = nCols + 2*halfBox;
padCols = (1:nPad)';
outCols = (1:nCols)';
maxSteps = 4;

% colHist(j, v+1): count of value v in padded column j, over the window
% rows of output row 1.
firstRows = paddedT(:, 1:window);
colHist = single(accumarray([repmat(padCols, window, 1), firstRows(:) + 1], 1, [nPad 256]));
[med, below] = searchMedian(colHist, outCols, window, medianRank);

backgroundT = zeros(nCols, nRows);
backgroundT(:, 1) = med;
for row = 2:nRows
    % Slide every column histogram down one row.
    leaving = paddedT(:, row - 1);
    entering = paddedT(:, row + 2*halfBox);
    colHist(padCols + nPad*leaving) = colHist(padCols + nPad*leaving) - 1;
    colHist(padCols + nPad*entering) = colHist(padCols + nPad*entering) + 1;

    % New count below each output column's old median: add the entering
    % pixels below it and drop the leaving ones, over the window columns.
    low = min(med);
    levels = low:max(med);
    change = single(entering < levels) - single(leaving < levels);
    changeSums = cumsum([zeros(1, numel(levels), "single"); change], 1);
    at = outCols + (nPad + 1)*(med - low);
    below = below + changeSums(at + window) - changeSums(at);

    % Window counts of the levels near the old medians.
    bandLow = max(low - maxSteps, 0);
    bandHigh = min(max(med) + maxSteps, 255);
    bandSums = cumsum([zeros(1, bandHigh - bandLow + 1, "single"); ...
        colHist(:, bandLow + 1:bandHigh + 1)], 1);

    % Move each median until count(< med) <= medianRank < count(<= med).
    active = outCols;
    for step = 1:maxSteps
        at = active + (nPad + 1)*(med(active) - bandLow);
        atMed = bandSums(at + window) - bandSums(at);
        goUp = below(active) + atMed <= medianRank;
        goDown = below(active) > medianRank;
        up = active(goUp);
        below(up) = below(up) + atMed(goUp);
        med(up) = med(up) + 1;
        down = active(goDown);
        med(down) = med(down) - 1;
        at = down + (nPad + 1)*(med(down) - bandLow);
        below(down) = below(down) - (bandSums(at + window) - bandSums(at));
        active = [up; down];
        if isempty(active)
            break
        end
    end
    if ~isempty(active)
        % Further than the band reaches: search these columns afresh.
        [med(active), below(active)] = searchMedian(colHist, active, window, medianRank);
    end
    backgroundT(:, row) = med;
end
background = backgroundT';
end

function [med, below] = searchMedian(colHist, cols, window, medianRank)
% searchMedian  Median and count below it, from the full 256-level window
%   histograms of output columns cols.
colSums = cumsum([zeros(1, 256, "single"); colHist], 1);
windowHist = colSums(cols + window, :) - colSums(cols, :);
cumHist = cumsum(windowHist, 2);
med = sum(cumHist <= medianRank, 2);
below = zeros(numel(cols), 1, "single");
hasBelow = med > 0;
below(hasBelow) = cumHist(sub2ind(size(cumHist), find(hasBelow), med(hasBelow)));
end

function newImage = downsampleImage(oldImage, downsample, handleEdges)
% downsampleImage  Average each block of pixels into one pixel.
%   newImage = downsampleImage(oldImage, downsample, handleEdges)
%   averages each (downsample x downsample) block of oldImage. With
%   handleEdges true, the partial blocks at the right and top edges are
%   averaged too; with false they are dropped. oldImage is rounded to
%   single first (the C image is float), and newImage is a double
%   holding exact float32 values.
%
%   Port of "average_image_f" (util/mathutil.c, through
%   average_weighted_image_f with no weights), bit-exact with it. The C
%   code sums each block in float32, rows outer and columns inner, then
%   divides the float32 sum by the float32 pixel count. Here the loop
%   runs over the downsample^2 in-block offsets in that same order,
%   vectorized over every output pixel at once; blocks cut short by the
%   image edge skip their missing offsets, as the C loop's breaks do
%   (see gaussianSmooth for why float32 matters here).

oldImage = single(oldImage);
oldWidth = size(oldImage, 2);
oldHeight = size(oldImage, 1);

% Get the dimensions of the downsampled image
[newWidth, newHeight] = getOutputImageSize(oldWidth, oldHeight, downsample, handleEdges);

% Accumulate over the full EDGE_AVERAGE grid; with handleEdges false the
% partial edge blocks are simply cropped off below (every kept block is a
% full one, identical either way).
fullHeight = ceil(oldHeight/downsample);
fullWidth = ceil(oldWidth/downsample);
total = zeros(fullHeight, fullWidth, "single");
nAdded = zeros(fullHeight, fullWidth, "single");
for dy = 0:downsample-1
    rows = 1+dy:downsample:oldHeight;
    outRows = (rows - 1 - dy)/downsample + 1;
    for dx = 0:downsample-1
        cols = 1+dx:downsample:oldWidth;
        outCols = (cols - 1 - dx)/downsample + 1;
        total(outRows, outCols) = total(outRows, outCols) + oldImage(rows, cols);
        nAdded(outRows, outCols) = nAdded(outRows, outCols) + 1;
    end
end

newImage = double(total(1:newHeight, 1:newWidth)./nAdded(1:newHeight, 1:newWidth));
end

function [newW, newH] = getOutputImageSize(oldW, oldH, downsample, handleEdges)
% getOutputImageSize  Size of an image after downsampling.
%   [newW, newH] = getOutputImageSize(oldW, oldH, downsample, handleEdges)
%   is the width and height, in pixels, of an oldW x oldH image
%   downsampled by downsample: rounded up with handleEdges true, down
%   with false.
%
%   Port of "get_output_image_size" (util/mathutil.c).

if handleEdges
    newH = fix((oldH + downsample - 1)/downsample);
    newW = fix((oldW + downsample - 1)/downsample);
else
    newH = fix(oldH/downsample);
    newW = fix(oldW/downsample);
end

end

function order = sortByBrightness(flux, background, matchAstrometrySort)
% sortByBrightness  Order the sources brightest first, by two measures.
%   order = sortByBrightness(flux, background, matchAstrometrySort)
%   sorts the sources by flux and, separately, by flux + background
%   (the flux before background subtraction), then interleaves the two
%   orders, taking each one's next unused source in turn (flux's first),
%   so a source that is bright by either measure ends up near the front.
%   order is a permutation (1-based indices into flux and background) to
%   apply to every per-source column, e.g. xcen = xcen(order).
%   matchAstrometrySort true sorts with astrometrySortOrder, which puts
%   ties in astrometry.net 0.97's order (its bundled FreeBSD qsort_r);
%   false uses MATLAB's stable sort.
%
%   Port of "resort_xylist" (solver/resort-xylist.c), with its
%   "ascending" flag false (brightest first): augment-xylist.c never
%   sets it. Ties do occur in practice, so the tie order matters.

totalFlux = flux(:) + background(:);  % non-background-subtracted flux
fluxColumn = flux(:);

if matchAstrometrySort
    fluxOrder = astrometrySortOrder(fluxColumn, "descend");
    totalOrder = astrometrySortOrder(totalFlux, "descend");
else
    [~, fluxOrder] = sort(fluxColumn, "descend");
    [~, totalOrder] = sort(totalFlux, "descend");
end

% Interleave: [fluxOrder(1) totalOrder(1) fluxOrder(2) totalOrder(2) ...],
% then keep only each value's first occurrence, in order -- this reproduces
% resort-xylist.c's "take perm1(i), then perm2(i), skipping already-used
% indices" loop exactly, since every index 1..N appears in this interleaved
% list exactly twice (once via each permutation).
interleaved = reshape([fluxOrder'; totalOrder'], 1, []);
order = unique(interleaved, "stable");

end

function order = spreadSourcesSpatially(x, y, nBins)
% spreadSourcesSpatially  Reorder sources so they spread over the field.
%   order = spreadSourcesSpatially(x, y, nBins) bins the brightness-sorted
%   source positions x, y into an nBinsX x nBinsY grid (about nBins bins
%   in all, shaped to the field's aspect ratio), then takes the bins
%   round-robin: every bin's first source (in brightness order), then
%   every bin's second, and so on, so a bright star is not buried behind
%   a dense cluster. Nothing is removed for density. order is a
%   permutation (1-based indices into x and y) to apply to every
%   per-source column, e.g. starX = starX(order). It can be shorter than
%   x: sources with a non-finite x or y are dropped, as uniformize.py's
%   "T.cut(I)" does.
%
%   Port of "uniformize" (util/uniformize.py); nBins is its "-n" option.
%   nBinsX and nBinsY are rounded with roundHalfEven (numpy's
%   round-half-to-even), not MATLAB's round: nBins/nBinsX is often a
%   half-integer (10/4 = 2.5).

nPoints = numel(x);
allIds = (1:nPoints)';
x = x(:);
y = y(:);

finite = isfinite(x) & isfinite(y);
finiteIds = allIds(finite);
x = x(finite);
y = y(finite);
nFinite = numel(x);

if nFinite == 0
    order = finiteIds;
    return
end

W = max(x) - min(x);
H = max(y) - min(y);
if W == 0 || H == 0
    order = finiteIds;
    return
end

nBinsX = max(1, roundHalfEven(W/sqrt(W*H/nBins)));
nBinsY = max(1, roundHalfEven(nBins/nBinsX));

binX = min(max(floor((x - min(x))/W*nBinsX), 0), nBinsX - 1);
binY = min(max(floor((y - min(y))/H*nBinsY), 0), nBinsY - 1);
binId = binY*nBinsX + binX;  % 0-based linear bin index, matching uniformize.py

% Rank each point within its bin, 0-based, in encounter order (the
% brightness order coming in from sortByBrightness), as uniformize.py's
% "bins[i].append(j)" loop appends bin members in increasing j order.
[~, ~, groupId] = unique(binId);
% sort is stable: this groups the points while keeping encounter order
% within each group.
[sortedGroup, sortPos] = sort(groupId);
% sortedGroup is ascending, so this is each group's start position.
[~, firstPos] = unique(sortedGroup);
sortedRank = (1:nFinite)' - firstPos(sortedGroup);
binRank = zeros(nFinite, 1);
binRank(sortPos) = sortedRank;

% Final order: by rank ascending (round-robin depth), ties broken by
% encounter order -- exactly uniformize.py's per-round "thisrow.sort()"
% (sorting by original row index) followed by concatenating rounds in
% increasing depth order.
% Ascending; sort is stable for numeric arrays, so ties keep encounter
% order.
[~, withinFiniteOrder] = sort(binRank);
order = finiteIds(withinFiniteOrder);

end

function rounded = roundHalfEven(x)
% roundHalfEven  Round half to even, as numpy.round does.
%   rounded = roundHalfEven(x) rounds the real, nonnegative scalar or
%   array x to the nearest integer, and a half-integer to the nearest
%   even integer ("banker's rounding"). MATLAB's round rounds half away
%   from zero instead. uniformize.py's "NY = round(n / float(NX))" often
%   lands on a half-integer: 10/4 = 2.5 rounds to 2 in numpy, 3 in
%   MATLAB.

floorX = floor(x);
frac = x - floorX;
rounded = floorX;
rounded(frac > 0.5) = floorX(frac > 0.5) + 1;
tie = (frac == 0.5);
tieUp = tie & (mod(floorX, 2) ~= 0);
rounded(tieUp) = floorX(tieUp) + 1;

end

function order = keepFirstSources(nRows, maxObjects)
% keepFirstSources  Indices of the first sources to keep.
%   order = keepFirstSources(nRows, maxObjects) is (1:maxObjects)' if
%   maxObjects is positive and less than nRows, otherwise (1:nRows)'.
%   Apply it to every per-source column, e.g. starX = starX(order). The
%   list is already sorted and uniformized, so the first sources are
%   the best ones.
%
%   Port of "cut_table" (solver/cut-table.c), which copies the first
%   "cutobjs" rows of the table without reading or reordering them.
%   augment-xylist.c calls it only when solve-field's --objs is given
%   (MaxObjects here).

if maxObjects <= 0 || maxObjects >= nRows
    order = (1:nRows)';
else
    order = (1:maxObjects)';
end

end

function writeAxy(axyFileName, starX, starY, flux, background, params)
% writeAxy  Write the star list to a .axy file.
%
%   writeAxy(axyFileName, starX, starY, flux, background, params) writes
%   the stars as solve-field's augment-xylist writes them: a primary
%   header with the image size and a few solver keywords, then a
%   "SOURCES" table with columns X, Y, FLUX and BACKGROUND (float32),
%   whose header records the image2xy settings used. The file is
%   replaced if it exists.
%
%   Input Arguments
%     axyFileName - File to write
%       character vector or string scalar
%     starX, starY - Star positions
%       vectors, in FITS pixel coordinates (the center of the lower-left
%       pixel is (1, 1))
%     flux, background - Each star's flux and background
%       vectors, in image units
%     params - The settings to record
%       struct with fields W and H (image size), sigma (the noise
%       estimate), and dpsf, plim, dlim, saddle, maxper, maxnpeaks,
%       maxsize and halfbox (the image2xy settings)
%
%   Porting Notes
%     Port of the .axy writing of augment_xylist
%     (solver/augment-xylist.c) and of the table header of
%     image2xy_files (solver/image2xy-files.c), for a solve-field run
%     with no options. The primary header has the keywords
%     augment_xylist writes then (ANRUN, ANTWEAK, ANTWEAKO=2), not the
%     ones solve-field's options would add, such as the scale, depth,
%     RA/Dec, CRPIX and output-file keywords. ANVERUNI and ANVERDUP are
%     left out: they record the VerifyUniformize and VerifyDedup solve
%     options, which extractStars doesn't know (and solve-field always
%     writes ANVERDUP = F, as augment_xylist never sets verify_dedup).
%     solveField reads only IMAGEW and IMAGEH from the header and takes
%     the rest as arguments.
%
%   See also extractStars, solveField, writeFitsTable.

[fptr, closer] = createFitsFile(axyFileName); %#ok<ASGLU> CLOSER closes the file only after an error

% --- Primary header ---
matlab.io.fits.writeKey(fptr, "LONGSTRN", "OGIP 1.0", ...
    "The OGIP long string convention may be used");
matlab.io.fits.writeComment(fptr, ...
    "This FITS file may contain long string keyword values that are");
matlab.io.fits.writeComment(fptr, ...
    "continued over multiple keywords.  This convention uses the  '&'");
matlab.io.fits.writeComment(fptr, ...
    "character at the end of the string which is then continued");
matlab.io.fits.writeComment(fptr, ...
    "on subsequent keywords whose name = 'CONTINUE'.");
matlab.io.fits.writeKey(fptr, "IMAGEW", int32(params.W), "image width");
matlab.io.fits.writeKey(fptr, "IMAGEH", int32(params.H), "image height");
matlab.io.fits.writeKey(fptr, "ANRUN", true, "Solve this field!");
matlab.io.fits.writeKey(fptr, "ANTWEAK", true, "Tweak: yes please!");
matlab.io.fits.writeKey(fptr, "ANTWEAKO", int32(2), "Tweak order");

% --- Extension 1: SOURCES binary table ---
writeFitsTable(fptr, "SOURCES", {
    "X", "1E", "pix", single(starX(:))
    "Y", "1E", "pix", single(starY(:))
    "FLUX", "1E", "unknown", single(flux(:))
    "BACKGROUND", "1E", "unknown", single(background(:))});

matlab.io.fits.writeKey(fptr, "SRCEXT", int32(1), "Extension number in src image");
matlab.io.fits.writeKey(fptr, "IMAGEW", int32(params.W), "Input image width");
matlab.io.fits.writeKey(fptr, "IMAGEH", int32(params.H), "Input image height");
matlab.io.fits.writeKey(fptr, "ESTSIGMA", params.sigma, "Estimated source image variance");
matlab.io.fits.writeKey(fptr, "DPSF", params.dpsf, "image2xy Assumed gaussian psf width");
matlab.io.fits.writeKey(fptr, "PLIM", params.plim, "image2xy Significance to keep");
matlab.io.fits.writeKey(fptr, "DLIM", params.dlim, "image2xy Closest two peaks can be");
matlab.io.fits.writeKey(fptr, "SADDLE", params.saddle, "image2xy Saddle difference (in sig)");
matlab.io.fits.writeKey(fptr, "MAXPER", int32(params.maxper), "image2xy Max num of peaks per object");
matlab.io.fits.writeKey(fptr, "MAXPEAKS", int32(params.maxnpeaks), "image2xy Max num of peaks total");
matlab.io.fits.writeKey(fptr, "MAXSIZE", int32(params.maxsize), "image2xy Max size for extended objects");
matlab.io.fits.writeKey(fptr, "HALFBOX", int32(params.halfbox), "image2xy Half-size for sliding sky window");
matlab.io.fits.writeComment(fptr, ...
    "The X and Y points are specified assuming 1,1 is the center of the leftm");
matlab.io.fits.writeComment(fptr, ...
    "ost bottom pixel of the image in accordance with the FITS standard.");

matlab.io.fits.closeFile(fptr); % a failed close (buffer flush) is an error here

end

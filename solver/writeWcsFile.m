function writeWcsFile(wcsFileName, matchObj)
% writeWcsFile  Write the .wcs file: the solution as a FITS header.
%
%   writeWcsFile(wcsFileName, matchObj) writes the solution as the
%   primary header of a FITS file with no data, replacing any existing
%   file: the TAN or TAN-SIP keywords, IMAGEW and IMAGEH if they are
%   positive, FIELDID if the field has a name, and the
%   "-- properties of the matching quad: --" comment block.
%
%   Input Arguments
%     wcsFileName - File to write
%       character vector or string scalar
%     matchObj - The solution
%       MatchObj struct
%
%   Algorithm
%     Section 6.7 of PlateSolvingAlgorithm.md, final outputs.
%
%   Porting Notes
%     Port of write_wcs_file (solver/onefield.c), with tan_add_to_header,
%     sip_add_to_header, wcs_hdr_common and add_polynomial
%     (util/sip_qfits.c). As in the C code, the comment block always
%     lists 4 stars and 4 field stars, padded with 0 for a 3-star quad,
%     and the field stars are 0-based.
%
%     The values are the same as solve-field's, but CFITSIO formats some
%     cards differently from astrometry.net's qfits (for example 512.
%     for 512), and the standard keywords have CFITSIO's comments. The
%     HISTORY block of run settings is not ported.
%
%   See also writeSolutionOutputs, getSolutionSip.

[fptr, closer] = createFitsFile(wcsFileName); %#ok<ASGLU> CLOSER closes the file only after an error

% The TAN keywords (from the SIP solution's TAN part, if it has one).
hasSip = ~isempty(matchObj.sip);
if hasSip
    tanWcs = matchObj.sip.wcstan;
else
    tanWcs = matchObj.wcs;
end

matlab.io.fits.writeKey(fptr, "WCSAXES", 2);
if tanWcs.sin
    ctype1 = "RA---SIN";
    ctype2 = "DEC--SIN";
    ctype1Comment = "SIN projection";
    ctype2Comment = "SIN projection";
else
    ctype1 = "RA---TAN";
    ctype2 = "DEC--TAN";
    ctype1Comment = "TAN (gnomic) projection";
    ctype2Comment = "TAN (gnomic) projection";
end
if hasSip
    ctype1 = ctype1 + "-SIP";
    ctype2 = ctype2 + "-SIP";
    ctype1Comment = ctype1Comment + " + SIP distortions";
    ctype2Comment = ctype2Comment + " + SIP distortions";
end
matlab.io.fits.writeKey(fptr, "CTYPE1", ctype1, ctype1Comment);
matlab.io.fits.writeKey(fptr, "CTYPE2", ctype2, ctype2Comment);
matlab.io.fits.writeKey(fptr, "EQUINOX", 2000.0, "Equatorial coordinates definition (yr)");
matlab.io.fits.writeKey(fptr, "LONPOLE", 180.0);
matlab.io.fits.writeKey(fptr, "LATPOLE", 0.0);
matlab.io.fits.writeKey(fptr, "CRVAL1", tanWcs.crval(1), "RA  of reference point");
matlab.io.fits.writeKey(fptr, "CRVAL2", tanWcs.crval(2), "DEC of reference point");
matlab.io.fits.writeKey(fptr, "CRPIX1", tanWcs.crpix(1), "X reference pixel");
matlab.io.fits.writeKey(fptr, "CRPIX2", tanWcs.crpix(2), "Y reference pixel");
matlab.io.fits.writeKey(fptr, "CUNIT1", "deg", "X pixel scale units");
matlab.io.fits.writeKey(fptr, "CUNIT2", "deg", "Y pixel scale units");
matlab.io.fits.writeKey(fptr, "CD1_1", tanWcs.cd(1, 1), "Transformation matrix");
matlab.io.fits.writeKey(fptr, "CD1_2", tanWcs.cd(1, 2));
matlab.io.fits.writeKey(fptr, "CD2_1", tanWcs.cd(2, 1));
matlab.io.fits.writeKey(fptr, "CD2_2", tanWcs.cd(2, 2));
if tanWcs.imagew > 0
    matlab.io.fits.writeKey(fptr, "IMAGEW", tanWcs.imagew, "Image width,  in pixels.");
end
if tanWcs.imageh > 0
    matlab.io.fits.writeKey(fptr, "IMAGEH", tanWcs.imageh, "Image height, in pixels.");
end

if hasSip
    sip = matchObj.sip;
    matlab.io.fits.writeKey(fptr, "A_ORDER", sip.a_order, "Polynomial order, axis 1");
    writeSipPolynomial(fptr, "A", sip.a_order, sip.a);
    matlab.io.fits.writeKey(fptr, "B_ORDER", sip.b_order, "Polynomial order, axis 2");
    writeSipPolynomial(fptr, "B", sip.b_order, sip.b);
    matlab.io.fits.writeKey(fptr, "AP_ORDER", sip.ap_order, "Inv polynomial order, axis 1");
    writeSipPolynomial(fptr, "AP", sip.ap_order, sip.ap);
    matlab.io.fits.writeKey(fptr, "BP_ORDER", sip.bp_order, "Inv polynomial order, axis 2");
    writeSipPolynomial(fptr, "BP", sip.bp_order, sip.bp);
end

if strlength(string(matchObj.fieldName)) > 0
    matlab.io.fits.writeKey(fptr, "FIELDID", char(matchObj.fieldName), "Field name (copied from input field)");
end

% The comment block about the matching quad, after the keywords.
paddedStars = zeros(1, 4);
paddedStars(1:matchObj.dimquads) = matchObj.star(1:matchObj.dimquads);
paddedFields = zeros(1, 4);
paddedFields(1:matchObj.dimquads) = matchObj.field(1:matchObj.dimquads) - 1; % 0-based, as in C

matlab.io.fits.writeComment(fptr, "-- properties of the matching quad: --");
matlab.io.fits.writeComment(fptr, sprintf("index id: %d", matchObj.indexId));
matlab.io.fits.writeComment(fptr, sprintf("index healpix: %d", matchObj.healpix));
matlab.io.fits.writeComment(fptr, sprintf("index hpnside: %d", matchObj.hpNside));
matlab.io.fits.writeComment(fptr, sprintf("log odds: %g", matchObj.logodds));
matlab.io.fits.writeComment(fptr, sprintf("odds: %g", exp(matchObj.logodds)));
matlab.io.fits.writeComment(fptr, sprintf("quadno: %d", matchObj.quadNo));
matlab.io.fits.writeComment(fptr, sprintf("stars: %d,%d,%d,%d", paddedStars));
matlab.io.fits.writeComment(fptr, sprintf("field: %d,%d,%d,%d", paddedFields));
matlab.io.fits.writeComment(fptr, sprintf("code error: %g", sqrt(matchObj.codeErr)));
matlab.io.fits.writeComment(fptr, sprintf("nmatch: %d", matchObj.nmatch));
matlab.io.fits.writeComment(fptr, sprintf("nconflict: %d", matchObj.nconflict));
matlab.io.fits.writeComment(fptr, sprintf("nfield: %d", matchObj.nfield));
matlab.io.fits.writeComment(fptr, sprintf("nindex: %d", matchObj.nindex));
matlab.io.fits.writeComment(fptr, sprintf("scale: %g arcsec/pix", matchObj.scale));
matlab.io.fits.writeComment(fptr, sprintf("parity: %d", double(matchObj.parity)));
matlab.io.fits.writeComment(fptr, sprintf("quads tried: %d", matchObj.quadsTried));
matlab.io.fits.writeComment(fptr, sprintf("quads matched: %d", matchObj.quadsMatched));
matlab.io.fits.writeComment(fptr, sprintf("quads verified: %d", matchObj.nVerified));
matlab.io.fits.writeComment(fptr, sprintf("objs tried: %d", matchObj.objsTried));
matlab.io.fits.writeComment(fptr, sprintf("cpu time: %g", matchObj.timeUsed));
matlab.io.fits.writeComment(fptr, "--");

matlab.io.fits.closeFile(fptr); % a failed close (buffer flush) is an error here

end

function writeSipPolynomial(fptr, prefix, order, coefficients)
% writeSipPolynomial  Write the keywords of one SIP polynomial.
%   writeSipPolynomial(fptr, prefix, order, coefficients) writes
%   <prefix>_<i>_<j> for every i + j <= order, including the constant
%   and linear terms ("the standard isn't clear on whether these are
%   allowed", says the C code).
%
%   Port of add_polynomial (util/sip_qfits.c).
for i = 0:order
    for j = 0:(order - i)
        matlab.io.fits.writeKey(fptr, sprintf("%s_%d_%d", prefix, i, j), coefficients(i+1, j+1));
    end
end
end

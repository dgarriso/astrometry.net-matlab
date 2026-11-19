function writeCorrFile(corrFileName, matchObj, refRaDec, fieldXY, fieldFlux, fieldBackground)
% writeCorrFile  Write the .corr file: the matched field and index stars.
%
%   writeCorrFile(corrFileName, matchObj, refRaDec, fieldXY, fieldFlux,
%   fieldBackground) writes one row for each field star that matched an
%   index star, replacing any existing file. The "CORR" table has
%   columns field_x, field_y, field_ra, field_dec, index_x, index_y,
%   index_ra, index_dec, index_id, field_id, match_weight, FLUX and
%   BACKGROUND. field_ra and field_dec are the field star projected
%   through the solution (sipPixelToRadec); index_x and index_y are the
%   index star projected the other way (sipRadecToPixel). index_id and
%   field_id are 0-based, as in the C code.
%
%   Input Arguments
%     corrFileName - File to write
%       character vector or string scalar
%     matchObj - The solution
%       MatchObj struct (uses theta, matchodds, sip and wcs)
%     refRaDec - Index star positions
%       N-by-2 double, [ra dec] in degrees, in the order theta refers to
%     fieldXY - Field star positions
%       M-by-2 double, in pixels, in the .axy's order
%     fieldFlux, fieldBackground - Field star flux and background
%       M-by-1 double each, from the .axy
%
%   Algorithm
%     Section 6.7 of PlateSolvingAlgorithm.md, final outputs.
%
%   Porting Notes
%     Port of write_corr_file (solver/onefield.c), with the solution
%     chosen as "mo->sip ? mo->sip : sip_wrap_tan(...)" (getSolutionSip).
%     FLUX and BACKGROUND are always written, since the C code always
%     carries the .axy's columns along. The index star tag-along
%     columns (--tag) are not ported.
%
%   See also writeSolutionOutputs, getSolutionSip, verifyLogOddsToWeight.

sip = getSolutionSip(matchObj);

% Only the field stars with a match get a row.
matchedField = find(matchObj.theta >= 1);

fieldX = fieldXY(matchedField, 1);
fieldY = fieldXY(matchedField, 2);
[fieldRa, fieldDec] = sipPixelToRadec(sip, fieldX, fieldY);

refIds = matchObj.theta(matchedField);
indexRa = refRaDec(refIds, 1);
indexDec = refRaDec(refIds, 2);
[indexX, indexY] = sipRadecToPixel(sip, indexRa, indexDec);

indexId0 = refIds - 1; % 0-based, as in C
fieldId0 = matchedField - 1;
weight = verifyLogOddsToWeight(matchObj.matchodds(matchedField));

[fptr, closer] = createFitsFile(corrFileName); %#ok<ASGLU> CLOSER closes the file only after an error

writeFitsTable(fptr, "CORR", {
    "field_x", "1D", "pixels", fieldX
    "field_y", "1D", "pixels", fieldY
    "field_ra", "1D", "degrees", fieldRa
    "field_dec", "1D", "degrees", fieldDec
    "index_x", "1D", "pixels", indexX
    "index_y", "1D", "pixels", indexY
    "index_ra", "1D", "degrees", indexRa
    "index_dec", "1D", "degrees", indexDec
    "index_id", "1J", "none", int32(indexId0)
    "field_id", "1J", "none", int32(fieldId0)
    "match_weight", "1D", "none", weight
    "FLUX", "1E", "", single(fieldFlux(matchedField))
    "BACKGROUND", "1E", "", single(fieldBackground(matchedField))});

matlab.io.fits.closeFile(fptr); % a failed close (buffer flush) is an error here

end

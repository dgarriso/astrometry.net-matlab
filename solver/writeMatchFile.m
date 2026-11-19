function writeMatchFile(matchFileName, matchObj)
% writeMatchFile  Write the .match file: the solution as a table row.
%
%   writeMatchFile(matchFileName, matchObj) writes the solution as one
%   row of a "MATCH" table with the 36 columns of astrometry.net's
%   matchfile, replacing any existing file.
%
%   Two columns are easy to get wrong:
%     - QUADPDI holds the C struct field quadpix and QUADPIX holds
%       quadpix_orig; the names are the other way round from the
%       fields. (The two are equal in the solver.)
%     - FIELDOBJS is 0-based, as in the C code; STARS and IDS are
%       written as they are.
%
%   Input Arguments
%     matchFileName - File to write
%       character vector or string scalar
%     matchObj - The solution
%       MatchObj struct
%
%   Algorithm
%     Section 6.7 of PlateSolvingAlgorithm.md, final outputs.
%
%   Porting Notes
%     Port of write_match_file (solver/onefield.c) and
%     matchfile_write_match (util/matchfile.c), with the columns of its
%     add_columns, checked against a .match written by solve-field. The
%     HISTORY block of run settings is not ported.
%
%   See also writeSolutionOutputs, writeFitsTable.

maxStarsPerQuad = 5; % DQMAX, include/astrometry/starutil.h

[fptr, closer] = createFitsFile(matchFileName); %#ok<ASGLU> CLOSER closes the file only after an error

% The C struct's fixed-size arrays: padded with 0 to DQMAX stars.
paddedStars = zeros(1, maxStarsPerQuad, "int32");
paddedStars(1:matchObj.dimquads) = int32(matchObj.star);
paddedFieldObjs = zeros(1, maxStarsPerQuad, "int32");
paddedFieldObjs(1:matchObj.dimquads) = int32(matchObj.field - 1); % 0-based, as in C
paddedIds = zeros(1, maxStarsPerQuad, "int64");
paddedIds(1:matchObj.dimquads) = int64(matchObj.ids);

paddedQuadPdi = zeros(1, 2*maxStarsPerQuad);
paddedQuadPdi(1:2*matchObj.dimquads) = reshape(matchObj.quadpix.', 1, []); % interleaved x,y,x,y,...
paddedQuadPix = zeros(1, 2*maxStarsPerQuad);
paddedQuadPix(1:2*matchObj.dimquads) = reshape(matchObj.quadpixOrig.', 1, []);
paddedQuadXyz = zeros(1, 3*maxStarsPerQuad);
paddedQuadXyz(1:3*matchObj.dimquads) = reshape(matchObj.quadxyz.', 1, []);

cdRow = [matchObj.wcs.cd(1, 1), matchObj.wcs.cd(1, 2), matchObj.wcs.cd(2, 1), matchObj.wcs.cd(2, 2)];

% matchfile.c's add_columns, in order: {name, format, unit, value}.
writeFitsTable(fptr, "MATCH", {
    "QUAD", "1J", "", int32(matchObj.quadNo)
    "DIMQUADS", "1B", "", uint8(matchObj.dimquads)
    "STARS", "5J", "", paddedStars
    "FIELDOBJS", "5J", "", paddedFieldObjs
    "IDS", "5K", "", paddedIds
    "CODEERR", "1E", "", single(matchObj.codeErr)
    "QUADPDI", "10D", "", paddedQuadPdi
    "QUADPIX", "10D", "", paddedQuadPix
    "QUADXYZ", "15D", "", paddedQuadXyz
    "CENTERXYZ", "3D", "", matchObj.center(:).'
    "RADIUS", "1D", "DEG", matchObj.radiusDeg
    "NMATCH", "1J", "", int32(matchObj.nmatch)
    "NDISTRACT", "1J", "", int32(matchObj.ndistractor)
    "NCONFLICT", "1J", "", int32(matchObj.nconflict)
    "NFIELD", "1J", "", int32(matchObj.nfield)
    "NINDEX", "1J", "", int32(matchObj.nindex)
    "NAGREE", "1J", "", int32(0) % the C code never sets it
    "CRVAL", "2D", "", matchObj.wcs.crval(:).'
    "CRPIX", "2D", "", matchObj.wcs.crpix(:).'
    "CD", "4D", "", cdRow
    "WCS_VALID", "1L", "", true % always true for a solved matchObj
    "FIELDNUM", "1J", "", int32(matchObj.fieldNum)
    "FIELDID", "1J", "", int32(matchObj.fieldFile)
    "INDEXID", "1I", "", int16(matchObj.indexId)
    "HEALPIX", "1I", "", int16(matchObj.healpix)
    "HPNSIDE", "1I", "", int16(matchObj.hpNside)
    "FIELDNAME", "31A", "", padFieldName(matchObj.fieldName)
    "PARITY", "1L", "", logical(matchObj.parity)
    "QTRIED", "1J", "", int32(matchObj.quadsTried)
    "QMATCHED", "1J", "", int32(matchObj.quadsMatched)
    "QSCALEOK", "1J", "", int32(matchObj.quadsScaleOk)
    "QPEERS", "1I", "", int16(matchObj.quadNPeers)
    "NVERIFIED", "1J", "", int32(matchObj.nVerified)
    "TIMEUSED", "1E", "s", single(matchObj.timeUsed)
    "LOGODDS", "1E", "", single(matchObj.logodds)
    "WORSTLOGODDS", "1E", "", single(matchObj.worstlogodds)});

matlab.io.fits.closeFile(fptr); % a failed close (buffer flush) is an error here

end

function fieldName = padFieldName(fieldName)
% padFieldName  The field name as a char row for the 31A column.
%   fieldName = padFieldName(fieldName) converts it to char, and an
%   empty name (no FIELDID in the .axy, the usual case) to a single
%   blank: matlab.io.fits.writeCol rejects an empty char row, and a
%   blank looks the same as an empty FITS string.
fieldName = char(fieldName); % "" is not empty, but char("") is
if isempty(fieldName)
    fieldName = ' '; % char: writeCol needs a char row for the 31A column
end
end

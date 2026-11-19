function scaleInfo = readIndexScaleInfo(indexFileName)
% readIndexScaleInfo  Read the scale and sky coverage of an index file.
%
%   scaleInfo = readIndexScaleInfo(indexFileName) reads the keywords
%   that decide whether an index is searched: its quad size range, the
%   healpix it covers and the settings the search needs. Only the
%   headers are read, not the arrays.
%
%   The result for each file is kept for the MATLAB session and reused
%   while the file's size and modification date are unchanged (reading
%   the headers of several hundred index files takes over a second).
%   "clear readIndexScaleInfo" empties the cache.
%
%   Input Arguments
%     indexFileName - Index file
%       character vector or string scalar
%
%   Output Arguments
%     scaleInfo - The index's settings
%       struct with these fields:
%       indexFileName      The file name, as given.
%       indexid            The index's ID (INDEXID), such as 4107.
%       indexScaleUpper    Largest quad in the index, in arcseconds
%                          (SCALE_U, stored in radians).
%       indexScaleLower    Smallest quad, in arcseconds (SCALE_L).
%       healpix            The healpix the index covers (HEALPIX), or -1
%                          for an all-sky index.
%       hpnside            The healpix resolution (HPNSIDE).
%       dimquads           Stars per quad (DIMQUADS; 4 if absent).
%       cxLessThanDx       true if every code has cx <= dx (CXDX in the
%                          code tree's header; false if absent).
%       meanxLessThanHalf  true if every code also has cx + dx <= 1
%                          (CXDXLT1 in the code tree's header).
%       cutnside           Healpix resolution of the brightness cut of
%                          the stars (CUTNSIDE in the star tree's
%                          header; -1 if absent).
%       indexJitter        Positional error of the index stars, in
%                          arcseconds (JITTER in the star tree's header;
%                          1.0, DEFAULT_INDEX_JITTER, if absent or 0).
%
%   Algorithm
%     Sections 4.2 and 4.3 of PlateSolvingAlgorithm.md: what's inside
%     an index file, and picking which index files to search.
%
%   Porting Notes
%     Takes the place of loading an index in index_load's metadata-only
%     mode (util/index.c), with quadfile_get_index_scale_upper_arcsec and
%     _lower_arcsec, quadfile_open's DIMQUADS default (util/quadfile.c),
%     index_reload's CXDX and CXDXLT1 (util/index.c), and
%     startree_get_cut_nside and startree_get_jitter (util/starkd.c).
%     The code tree and star tree headers are found by their AN_FILE
%     keyword ("CKDT" and "SKDT"), not by a fixed HDU number. The
%     per-index JITTER matters: a 5200-series index has JITTER 0.1,
%     and using the default 1.0 changes the log-odds of a match.
%
%   See also solverEngine, findIndexFiles.

persistent cache
if isempty(cache)
    cache = configureDictionary("string", "struct");
end
% Use the cached result while the file's size and date are unchanged.
listing = dir(indexFileName);
if isempty(listing)
    scaleInfo = readFromFile(indexFileName); % reports the missing file
    return
end
key = string(indexFileName);
if isKey(cache, key)
    entry = cache(key);
    if entry.fileBytes == listing.bytes && entry.fileDate == listing.datenum
        scaleInfo = entry.scaleInfo;
        scaleInfo.indexFileName = indexFileName; % as given (char or string)
        return
    end
end
scaleInfo = readFromFile(indexFileName);
cache(key) = struct("scaleInfo", scaleInfo, "fileBytes", listing.bytes, "fileDate", listing.datenum);
end

function scaleInfo = readFromFile(indexFileName)
% readFromFile  Read the keywords above from the file's headers.
fptr = matlab.io.fits.openFile(indexFileName, "READONLY");
closer = onCleanup(@() matlab.io.fits.closeFile(fptr));

scaleUpperRad = toNumeric(matlab.io.fits.readKey(fptr, "SCALE_U"));
scaleLowerRad = toNumeric(matlab.io.fits.readKey(fptr, "SCALE_L"));
healpix = toNumeric(matlab.io.fits.readKey(fptr, "HEALPIX"));
nSide = toNumeric(matlab.io.fits.readKey(fptr, "HPNSIDE"));
indexId = toNumeric(matlab.io.fits.readKey(fptr, "INDEXID"));
starsPerQuad = readDimquads(fptr);
[cxLessThanDx, meanXBelowHalf] = readCxdxFlags(fptr);
cutNSide = readCutNside(fptr);
indexJitter = readIndexJitter(fptr);

degPerRad = 180/pi;
arcsecPerDeg = 3600;
scaleInfo.indexFileName = indexFileName;
scaleInfo.indexid = round(indexId);
scaleInfo.indexScaleUpper = scaleUpperRad*degPerRad*arcsecPerDeg;
scaleInfo.indexScaleLower = scaleLowerRad*degPerRad*arcsecPerDeg;
scaleInfo.healpix = round(healpix);
scaleInfo.hpnside = round(nSide);
scaleInfo.dimquads = starsPerQuad;
scaleInfo.cxLessThanDx = cxLessThanDx;
scaleInfo.meanxLessThanHalf = meanXBelowHalf;
scaleInfo.cutnside = cutNSide;
scaleInfo.indexJitter = indexJitter;

end

function indexJitter = readIndexJitter(fptr)
% readIndexJitter  The index's JITTER, in arcseconds.
%   indexJitter = readIndexJitter(fptr) reads JITTER from the star tree
%   extension (AN_FILE = 'SKDT'), as 0.0 if the extension or keyword is
%   absent (qfits_header_getdouble's default), and then uses
%   DEFAULT_INDEX_JITTER if the value is exactly 0.0, as index_load
%   does.
defaultJitter = 1.0; % include/astrometry/index.h

indexJitter = 0.0;
skdtHdu = findExtension(fptr, "SKDT");
if skdtHdu ~= 0
    matlab.io.fits.movAbsHDU(fptr, skdtHdu);
    indexJitter = toNumeric(readKeyOrDefault(fptr, "JITTER", 0.0));
end

% Exact comparison on purpose: index_load's own "== 0.0" test.
if indexJitter == 0.0
    indexJitter = defaultJitter;
end
end

function cutNSide = readCutNside(fptr)
% readCutNside  The index's CUTNSIDE.
%   cutNSide = readCutNside(fptr) reads CUTNSIDE from the star tree
%   extension (AN_FILE = 'SKDT'), as -1 if the extension or keyword is
%   absent (qfits_header_getint's default).
cutNSide = -1;
skdtHdu = findExtension(fptr, "SKDT");
if skdtHdu ~= 0
    matlab.io.fits.movAbsHDU(fptr, skdtHdu);
    cutNSide = round(toNumeric(readKeyOrDefault(fptr, "CUTNSIDE", -1)));
end
end

function [cxLessThanDx, meanXBelowHalf] = readCxdxFlags(fptr)
% readCxdxFlags  The index's CXDX and CXDXLT1 flags.
%   [cxLessThanDx, meanXBelowHalf] = readCxdxFlags(fptr) reads them from
%   the code tree extension (AN_FILE = 'CKDT'), as false if the
%   extension or keyword is absent (qfits_header_getboolean's default).
cxLessThanDx = false;
meanXBelowHalf = false;
ckdtHdu = findExtension(fptr, "CKDT");
if ckdtHdu ~= 0
    matlab.io.fits.movAbsHDU(fptr, ckdtHdu);
    cxLessThanDx = readBooleanKey(fptr, "CXDX", false);
    meanXBelowHalf = readBooleanKey(fptr, "CXDXLT1", false);
end
end

function tf = readBooleanKey(fptr, keyword, defaultValue)
% readBooleanKey  A FITS boolean keyword as logical, or defaultValue if
%   it is missing.
raw = readKeyOrDefault(fptr, keyword, defaultValue);
if islogical(raw)
    tf = raw;
elseif isnumeric(raw)
    tf = logical(raw);
else
    tf = strcmpi(strtrim(string(raw)), "T") || strcmpi(strtrim(string(raw)), "true");
end
end

function starsPerQuad = readDimquads(fptr)
% readDimquads  The index's DIMQUADS, or 4 if absent.
%   starsPerQuad = readDimquads(fptr) reads it from the current HDU,
%   which is the primary HDU when this is called. 4 is quadfile_open's
%   default.
starsPerQuad = round(toNumeric(readKeyOrDefault(fptr, "DIMQUADS", 4)));
end

function hdu = findExtension(fptr, anFileValue)
% findExtension  The HDU with a given AN_FILE value.
%   hdu = findExtension(fptr, anFileValue) is the number of the first
%   HDU whose AN_FILE keyword is anFileValue, or 0 if there is none.
hdu = 0;
nHdus = matlab.io.fits.getNumHDUs(fptr);
for h = 1:nHdus
    matlab.io.fits.movAbsHDU(fptr, h);
    anFile = readKeyOrDefault(fptr, "AN_FILE", "");
    if strcmp(strtrim(string(anFile)), anFileValue)
        hdu = h;
        break;
    end
end
end

function value = readKeyOrDefault(fptr, keyword, defaultValue)
% readKeyOrDefault  A keyword's value, or a default if it is missing.
%   value = readKeyOrDefault(fptr, keyword, defaultValue) reads keyword
%   from the current HDU. matlab.io.fits.readKey raises
%   MATLAB:imagesci:fits:libraryError ("keyword not found", CFITSIO
%   error 202) for a missing keyword; only that error gives the
%   default, and any other is rethrown.
try
    value = matlab.io.fits.readKey(fptr, keyword);
catch err
    isMissing = strcmp(err.identifier, "MATLAB:imagesci:fits:libraryError") && ...
        contains(err.message, "keyword not found");
    if ~isMissing
        rethrow(err);
    end
    value = defaultValue;
end
end

function value = toNumeric(x)
% toNumeric  A keyword value as double.
%   value = toNumeric(x) converts x to double. matlab.io.fits.readKey
%   returns some numeric keywords as text, depending on the card.
if ischar(x) || isstring(x)
    value = str2double(x);
else
    value = double(x);
end
end

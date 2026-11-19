function indexData = parseIndexFits(fileName, readMode)
% parseIndexFits  Read an astrometry.net index file.
%
%   indexData = parseIndexFits(fileName, readMode) reads the code tree,
%   the quads, the star tree and the sweep numbers of an index file. In
%   "full" mode every array is read into memory. In "lazy" mode only the
%   headers and the small k-d tree structure arrays (splits, leaf
%   boundaries, ranges) are read now; the four large per-row arrays
%   (quads, codes, starsXYZ, sweep) are LazyIndexArray objects that read
%   rows on demand, with the same values. indexCommand uses "lazy".
%
%   The file is parsed byte by byte, never with matlab.io.fits.readCol
%   or fitsread. The k-d tree extensions and the quad table declare
%   their columns as FITS character ("nA") columns to carry raw binary
%   data, and readCol decodes those bytes as text, replacing any byte
%   that is not valid text with U+FFFD. This reader walks the FITS
%   2880-byte header and data blocks itself, using fread only.
%
%   Input Arguments
%     fileName - Index file
%       character vector or string scalar
%     readMode - How to read the large arrays
%       "full" | "lazy"
%
%   Output Arguments
%     indexData - The index
%       struct with these fields:
%       quads          Nquads-by-dimquads: the star IDs of each quad.
%       codes          Nquads-by-codeD: each quad's code, converted
%                      from the stored integers (raw./scale + minval).
%       codeLr         Last point (0-based) of each leaf of the code
%                      tree.
%       codeNinterior  Number of interior nodes of the code tree.
%       codeD          Dimensions of a code: 2 for 3-star quads, 4 for
%                      4-star quads.
%       codeScale, codeMinval
%                      Conversion of the code tree's stored integers.
%       codeSplitVal, codeSplitDim
%                      Split value and 1-based split dimension of each
%                      interior node (see decodeKdSplits). The number of
%                      bits that hold the dimension depends on codeD.
%       starsXYZ       Nstars-by-3: each star's unit vector.
%       starLr, starNinterior, starD, starScale, starMinval,
%       starSplitVal, starSplitDim
%                      The same, for the star tree (starD is 3).
%       sweep          Nstars-by-1: each star's sweep number, its
%                      brightness rank within its healpix.
%
%   Errors
%     parseIndexFits:unsupportedTreeLayout  The file has bounding-box or
%         separate split-dimension extensions. The astrometry.net index
%         files (4100, 4200 and 5200 series) have neither.
%     parseIndexFits:openFailed, :badColumnWidth, :badRangeExtension,
%     :shortRead, :truncatedHeader  The file cannot be read or is not
%         a valid index file.
%
%   Algorithm
%     Sections 4.2 and 4.4 of PlateSolvingAlgorithm.md: what's inside
%     an index file, and the k-d tree.
%
%   Porting Notes
%     Takes the place of the file reading of index_load (util/index.c)
%     and of libkd/kdtree_fits_io.c. Row r of each array is quad or star
%     r-1, in the file's own order.
%
%   See also indexCommand, LazyIndexArray, decodeKdSplits.

if readMode == "lazy"
    fileObj = LazyIndexFile(fileName); % stays open while the lazy arrays need it
    fid = fileObj.Fid;
else
    fileObj = [];
    [fid, reason] = fopen(fileName, "r");
    if fid < 0
        error("parseIndexFits:openFailed", "Could not open '%s': %s", fileName, reason);
    end
    closer = onCleanup(@() fclose(fid));
end

extensionMap = readFitsExtensionMap(fid);

% Only trees with split values are supported: no bounding boxes and no
% separate split-dimension arrays.
forbidden = ["kdtree_bb_codes", "kdtree_bb_stars", ...
    "kdtree_splitdim_codes", "kdtree_splitdim_stars"];
for k = 1:numel(forbidden)
    if isfield(extensionMap, forbidden(k))
        error("parseIndexFits:unsupportedTreeLayout", ...
            "parseIndexFits: '%s' contains a '%s' extension -- " + ...
            "this reader only supports KD_BUILD_SPLIT-only trees " + ...
            "(no bounding boxes, no separate splitdim array), the " + ...
            "layout of the astrometry.net 4100, 4200 and 5200 index series.", ...
            fileName, forbidden(k));
    end
end

% The quads; the code tree (points, leaf boundaries and splits); the star
% tree, the same way; and the sweep numbers.
indexData.quads = readRowArray(fid, fileObj, extensionMap.quads, "uint32", [], []);

[indexData.codes, indexData.codeScale, indexData.codeMinval, indexData.codeD] = ...
    readDequantizedTree(fid, fileObj, extensionMap, "codes", "uint16");
indexData.codeLr = double(readRawColumn(fid, extensionMap.kdtree_lr_codes, "int32"));
codeSplitRaw = double(readRawColumn(fid, extensionMap.kdtree_split_codes, "uint16"));
indexData.codeNinterior = numel(codeSplitRaw);
[indexData.codeSplitVal, indexData.codeSplitDim] = decodeKdSplits(codeSplitRaw, ...
    computeDimmask(indexData.codeD), indexData.codeScale, indexData.codeMinval);

[indexData.starsXYZ, indexData.starScale, indexData.starMinval, indexData.starD] = ...
    readDequantizedTree(fid, fileObj, extensionMap, "stars", "uint32");
indexData.starLr = double(readRawColumn(fid, extensionMap.kdtree_lr_stars, "int32"));
starSplitRaw = double(readRawColumn(fid, extensionMap.kdtree_split_stars, "uint32"));
indexData.starNinterior = numel(starSplitRaw);
[indexData.starSplitVal, indexData.starSplitDim] = decodeKdSplits(starSplitRaw, ...
    computeDimmask(indexData.starD), indexData.starScale, indexData.starMinval);

indexData.sweep = readRowArray(fid, fileObj, extensionMap.sweep, "uint8", [], []);

end

% =========================================================================
function array = readRowArray(fid, fileObj, extInfo, rawClass, scale, minValue)
% readRowArray  Read one large per-row array, now or on demand.
%   array = readRowArray(fid, fileObj, extInfo, rawClass, scale,
%   minValue) returns the converted matrix ("full" mode, fileObj empty)
%   or a LazyIndexArray that converts rows on demand with the same
%   formula ("lazy" mode). With scale empty, the values are
%   double(raw); otherwise double(raw)./scale + minValue.
if isempty(fileObj)
    raw = readRawColumn(fid, extInfo, rawClass);
    if isempty(scale)
        array = double(raw);
    else
        array = double(raw)./scale + minValue;
    end
else
    bytesPerElement = elementBytes(rawClass);
    elementsPerRow = extInfo.naxis1/bytesPerElement;
    if elementsPerRow ~= floor(elementsPerRow)
        error("parseIndexFits:badColumnWidth", ...
            "Extension '%s': row width %d bytes is not a multiple of %s's %d bytes.", ...
            extInfo.ttype1, extInfo.naxis1, rawClass, bytesPerElement);
    end
    array = LazyIndexArray(fileObj, extInfo, elementsPerRow, rawClass, scale, minValue);
end
end

% =========================================================================
function [treeData, scale, minValue, nDims] = readDequantizedTree(fid, fileObj, extensionMap, treeName, rawClass)
% readDequantizedTree  Read the points of a k-d tree as values.
%   [treeData, scale, minValue, nDims] = readDequantizedTree(fid,
%   fileObj, extensionMap, treeName, rawClass) reads extension
%   kdtree_data_<treeName> and converts its integers with extension
%   kdtree_range_<treeName>, which holds 2*D+1 doubles: minval(1:D),
%   maxval(1:D) and the scale DTYPE_MAX/max(maxval - minval), stored
%   in the file.
rangeInfo = extensionMap.("kdtree_range_" + treeName);
rangeValues = readRawColumn(fid, rangeInfo, "double");
rangeValues = rangeValues(:);
nDims = (numel(rangeValues) - 1)/2;
if nDims ~= floor(nDims)
    error("parseIndexFits:badRangeExtension", ...
        "kdtree_range_%s has %d values -- expected an odd 2*D+1.", treeName, numel(rangeValues));
end
minValue = rangeValues(1:nDims)';
scale = rangeValues(end);

dataInfo = extensionMap.("kdtree_data_" + treeName);
treeData = readRowArray(fid, fileObj, dataInfo, rawClass, scale, minValue);
end

% =========================================================================
function columnData = readRawColumn(fid, extInfo, matlabClass)
% readRawColumn  Read a whole binary-table column as numbers.
%   columnData = readRawColumn(fid, extInfo, matlabClass) reads the
%   column's raw bytes with fread and reinterprets them as matlabClass,
%   one row per table row (see the help above for why not readCol).
bytesPerElement = elementBytes(matlabClass);
elementsPerRow = extInfo.naxis1/bytesPerElement;
if elementsPerRow ~= floor(elementsPerRow)
    error("parseIndexFits:badColumnWidth", ...
        "Extension '%s': row width %d bytes is not a multiple of %s's %d bytes.", ...
        extInfo.ttype1, extInfo.naxis1, matlabClass, bytesPerElement);
end
fseek(fid, extInfo.dataStart, "bof");
nBytes = extInfo.naxis1*extInfo.naxis2;
raw = fread(fid, nBytes, "uint8=>uint8");
if numel(raw) ~= nBytes
    error("parseIndexFits:shortRead", ...
        "'%s', extension '%s': expected %d bytes, got %d (truncated file?).", ...
        fopen(fid), extInfo.ttype1, nBytes, numel(raw));
end
% astrometry.net writes these arrays in the machine's own byte order, not
% FITS's big-endian, so typecast needs no swap. The rows follow one
% another in the file, so each becomes a column, then the transpose.
typed = typecast(raw, matlabClass);
columnData = reshape(typed, elementsPerRow, extInfo.naxis2)';
end

% =========================================================================
function dimMask = computeDimmask(nDims)
% computeDimmask  Mask of the split-dimension bits of a k-d tree.
%   dimMask = computeDimmask(nDims) is 2^ceil(log2(nDims)) - 1: a packed
%   split value keeps the dimension in ceil(log2(nDims)) low bits, so
%   nDims 2 gives 1, and nDims 3 or 4 give 3.
%
%   Port of compute_splitbits (libkd/kdtree_internal.c).
powerOf2 = 1;
while powerOf2 < nDims
    powerOf2 = powerOf2*2;
end
dimMask = powerOf2 - 1;
end

% =========================================================================
function nBytes = elementBytes(matlabClass)
% elementBytes  Bytes per element of a MATLAB numeric class.
switch matlabClass
    case {"uint8", "int8"}
        nBytes = 1;
    case {"uint16", "int16"}
        nBytes = 2;
    case {"uint32", "int32"}
        nBytes = 4;
    case {"uint64", "int64", "double"}
        nBytes = 8;
    otherwise
        error("parseIndexFits:unknownClass", "Unknown class '%s'.", matlabClass);
end
end

% =========================================================================
function extensionMap = readFitsExtensionMap(fid)
% readFitsExtensionMap  Find every table extension of a FITS file.
%   extensionMap = readFitsExtensionMap(fid) walks the file's HDUs (each
%   a whole number of 2880-byte header blocks ending in an END card,
%   then NAXIS1*NAXIS2 + PCOUNT data bytes padded to the next 2880-byte
%   boundary). It returns a struct with one field per extension, named
%   by the extension's TTYPE1, holding dataStart, naxis1, naxis2 and
%   ttype1. HDUs without a TTYPE1, such as the primary HDU, are skipped.
fseek(fid, 0, "eof");
fileSize = ftell(fid);
fseek(fid, 0, "bof");
fitsBlockBytes = 2880;

% Each HDU is its header, then its data, padded to whole blocks.
extensionMap = struct();
offset = 0;
while offset < fileSize
    [naxis1, naxis2, pcount, ttype1, headerEnd] = readOneFitsHeader(fid, offset);
    dataStart = headerEnd;
    dataBytes = naxis1*naxis2 + pcount;
    dataBytesPadded = ceil(dataBytes/fitsBlockBytes)*fitsBlockBytes;
    if ~isempty(ttype1)
        key = matlab.lang.makeValidName(ttype1);
        extensionMap.(key) = struct("dataStart", dataStart, "naxis1", naxis1, ...
            "naxis2", naxis2, "ttype1", ttype1);
    end
    offset = dataStart + dataBytesPadded;
end
end

% =========================================================================
function [naxis1, naxis2, pcount, ttype1, position] = readOneFitsHeader(fid, startOffset)
% readOneFitsHeader  Read the keywords needed from one FITS header.
%   [naxis1, naxis2, pcount, ttype1, position] = readOneFitsHeader(fid,
%   startOffset) reads the header that starts at byte startOffset;
%   position is the byte after it.
fitsBlockBytes = 2880;
cardsPerBlock = 36;
fitsCardBytes = 80;
keyLength = 8;
valueColumn = 11;
naxis1 = 0;
naxis2 = 0;
pcount = 0;
ttype1 = ''; % char, like the value sliced from the header card below
position = startOffset;
done = false;
% Read 2880-byte blocks of 36 80-character cards until the END card.
while ~done
    fseek(fid, position, "bof");
    block = fread(fid, fitsBlockBytes, "uint8=>char")';
    if numel(block) < fitsBlockBytes
        error("parseIndexFits:truncatedHeader", ...
            "'%s': truncated FITS header block at byte offset %d.", fopen(fid), position);
    end
    position = position + fitsBlockBytes;
    for cardNo = 1:cardsPerBlock
        card = block((cardNo-1)*fitsCardBytes+1:cardNo*fitsCardBytes);
        key = strtrim(card(1:keyLength));
        switch key
            case {"NAXIS1", "NAXIS2", "PCOUNT"}
                % Fixed FITS card layout: keyword in columns 1-8, "= "
                % in 9-10, the value from column 11, then an optional
                % "/" comment. Sliced by column, not with regexp, which
                % was a large share of the time to open an index.
                valueField = card(valueColumn:end);
                slashPos = strfind(valueField, "/");
                if ~isempty(slashPos)
                    valueField = valueField(1:slashPos(1)-1);
                end
                value = str2double(strtrim(valueField));
                switch key
                    case "NAXIS1"
                        naxis1 = value;
                    case "NAXIS2"
                        naxis2 = value;
                    case "PCOUNT"
                        pcount = value;
                    otherwise
                        % Unreachable: the outer case admits only these.
                end
            case "TTYPE1"
                valueField = card(valueColumn:end);
                quotes = strfind(valueField, "'");
                if numel(quotes) >= 2
                    ttype1 = strtrim(valueField(quotes(1)+1:quotes(2)-1));
                end
            case "END"
                done = true;
            otherwise
                % The other header cards are not needed.
        end
        if done
            break;
        end
    end
end
end

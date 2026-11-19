function writeFitsTable(fptr, extensionName, columns)
% writeFitsTable  Append a binary-table extension to a FITS file.
%
%   writeFitsTable(fptr, extensionName, columns) appends a binary table
%   named extensionName to the open file fptr and writes its columns.
%   The new extension is the current HDU on return, so keywords written
%   next go into its header.
%
%   Input Arguments
%     fptr - The open file
%       matlab.io.fits file pointer (see createFitsFile)
%     extensionName - EXTNAME of the new extension
%       string scalar | character vector, such as "SOURCES"
%     columns - The table columns
%       N x 4 cell array, one row per table column in table order:
%       {name, format, unit, data}. format is a FITS TFORM such as "1E"
%       or "5J"; unit may be "". Each column's data holds one table row
%       per row of data (a 1 x K row vector fills one row of a
%       K-element column). The number of table rows is taken from the
%       first column's data. Columns with no data are left empty
%       (writeCol rejects empty data), so a table of zero rows is just
%       its header.
%
%   See also createFitsFile, writeAxy, writeMatchFile, writeRdlsFile,
%   writeCorrFile.

nRows = size(columns{1, 4}, 1);
matlab.io.fits.createTbl(fptr, "binary", nRows, string(columns(:, 1)'), string(columns(:, 2)'), ...
    string(columns(:, 3)'), extensionName);
for k = 1:size(columns, 1)
    if ~isempty(columns{k, 4})
        matlab.io.fits.writeCol(fptr, k, 1, columns{k, 4});
    end
end
end

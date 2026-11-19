function [fptr, closer] = createFitsFile(fileName)
% createFitsFile  Create a FITS file with an empty primary image.
%
%   [fptr, closer] = createFitsFile(fileName) creates fileName,
%   replacing any existing file of that name, with an empty primary
%   image, ready for header keywords and binary-table extensions (see
%   writeFitsTable). The caller keeps closer in a variable until its
%   own matlab.io.fits.closeFile(fptr), which closes the file on the
%   normal path so that a failed close is an error; closer closes the
%   file only if the caller exits on an error first.
%
%   Input Arguments
%     fileName - File to create
%       string scalar | character vector
%
%   Output Arguments
%     fptr - The open file
%       matlab.io.fits file pointer
%     closer - Cleanup after an error
%       onCleanup object that calls closeFitsIfOpen(fptr)
%
%   See also writeFitsTable, closeFitsIfOpen, writeAxy, writeWcsFile.

if isfile(fileName)
    delete(fileName);
end
fptr = matlab.io.fits.createFile(fileName);
closer = onCleanup(@() closeFitsIfOpen(fptr)); % closes only after an error
matlab.io.fits.createImg(fptr, "byte_img", []);
end

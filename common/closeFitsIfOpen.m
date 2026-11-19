function closeFitsIfOpen(fptr)
% closeFitsIfOpen  Close a FITS file unless it is already closed.
%
%   closeFitsIfOpen(fptr) closes the matlab.io.fits file fptr. It is the
%   onCleanup task that createFitsFile sets up for the FITS writers.
%   The writers close their file explicitly at the end of the normal
%   path, so that a failed close (CFITSIO flushes its buffers on close)
%   is an error there. The cleanup therefore only has work to do when
%   the writer stopped early on an error; after the normal close, fptr
%   is no longer valid and is skipped.
%
%   Input Arguments
%     fptr - The file
%       matlab.io.fits file pointer
%
%   Errors
%     Any close error other than MATLAB:imagesci:fits:invalidFilePointer
%     (the file is already closed) is rethrown, which onCleanup reports
%     as a warning.
%
%   See also createFitsFile.

try
    matlab.io.fits.closeFile(fptr);
catch err
    if ~strcmp(err.identifier, "MATLAB:imagesci:fits:invalidFilePointer")
        rethrow(err);
    end
    % Already closed by the writer's normal path: nothing to do.
end
end

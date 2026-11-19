function writeRdlsFile(rdlsFileName, refRaDec)
% writeRdlsFile  Write the .rdls file: RA and Dec of the index stars.
%
%   writeRdlsFile(rdlsFileName, refRaDec) writes the RA and Dec of every
%   index star in the solved field as an "RDLS" table with columns RA
%   and DEC, replacing any existing file.
%
%   Input Arguments
%     rdlsFileName - File to write
%       character vector or string scalar
%     refRaDec - Index star positions
%       N-by-2 double, [ra dec] in degrees
%
%   Algorithm
%     Section 6.7 of PlateSolvingAlgorithm.md, final outputs.
%
%   Porting Notes
%     Port of write_rdls_file (solver/onefield.c), through
%     rdlist_write_field. Not ported: sorting (solve-field
%     --sort-rdls), extra tag-along columns (--tag, --tag-all), and the
%     HISTORY block of run settings the C code adds to the header.
%
%   See also writeSolutionOutputs, createFitsFile, writeFitsTable.

[fptr, closer] = createFitsFile(rdlsFileName); %#ok<ASGLU> CLOSER closes the file only after an error
writeFitsTable(fptr, "RDLS", {
    "RA", "1D", "deg", refRaDec(:, 1)
    "DEC", "1D", "deg", refRaDec(:, 2)});

matlab.io.fits.closeFile(fptr); % a failed close (buffer flush) is an error here

end

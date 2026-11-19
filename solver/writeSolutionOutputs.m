function writeSolutionOutputs(matchObj, fieldXY, fieldFlux, fieldBackground, outputFiles)
% writeSolutionOutputs  Write the .match, .rdls, .wcs and .corr files.
%
%   writeSolutionOutputs(matchObj, fieldXY, fieldFlux, fieldBackground,
%   outputFiles) writes the four solution files of a solved field. The
%   index stars' RA and Dec are computed once here and passed to both
%   the .rdls and .corr writers, as the C solver computes them once.
%   solveField names the files and writes the .solved marker.
%
%   Input Arguments
%     matchObj - The solution
%       MatchObj struct, as solveField returns it
%     fieldXY - Field star positions
%       N-by-2 double, in pixels, in the .axy's order
%     fieldFlux, fieldBackground - Field star flux and background
%       N-by-1 double each, from the .axy
%     outputFiles - File names
%       string array: the .match, .rdls, .wcs and .corr files, in that
%       order (any further elements are ignored)
%
%   Algorithm
%     Section 6.7 of PlateSolvingAlgorithm.md, final outputs.
%
%   Porting Notes
%     Port of write_solutions (solver/onefield.c) and the RA/Dec
%     conversion of record_match_callback. A field has one solution, so
%     write_solutions' sort and duplicate removal do nothing and are not
%     ported, and neither is write_scamp_file (solve-field --scamp).
%
%   See also solveField, writeMatchFile, writeRdlsFile, writeWcsFile,
%   writeCorrFile.

% record_match_callback's conversion to RA and Dec, done once for both
% writeRdlsFile and writeCorrFile, as the C code stores it in
% mo->refradec.
[refRa, refDec] = xyzToRadec(matchObj.refxyz);
refRaDec = [refRa, refDec];

writeMatchFile(char(outputFiles(1)), matchObj);
writeRdlsFile(char(outputFiles(2)), refRaDec);
writeWcsFile(char(outputFiles(3)), matchObj);
writeCorrFile(char(outputFiles(4)), matchObj, refRaDec, fieldXY, fieldFlux, fieldBackground);

end

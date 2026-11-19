function mustBeSupportedImageType(fileName)
% mustBeSupportedImageType  Validate that a file is a supported image.
%
%   mustBeSupportedImageType(fileName) raises
%   extractStars:unsupportedImageType unless fileName ends in .jpg,
%   .jpeg, .png, .tif, .tiff, .fits, .fit or .fts, or in one of the
%   camera raw extensions .cr2, .cr3, .nef, .nrw, .arw, .raf, .orf,
%   .rw2, .pef or .dng, in any case. The arguments blocks of
%   extractStars and solveImage use it. To support another type, add
%   its extensions here and a reader for it in imageToPnm (or
%   extractStars).
%
%   Input Arguments
%     fileName - Image file name
%       character vector or string scalar
%
%   See also extractStars, solveImage, imageToPnm.

supported = [".jpg", ".jpeg", ".png", ".tif", ".tiff", ".fits", ".fit", ".fts", ...
    ".cr2", ".cr3", ".nef", ".nrw", ".arw", ".raf", ".orf", ".rw2", ".pef", ".dng"];
[~, ~, extension] = fileparts(fileName);
if ~any(strcmpi(extension, supported))
    error("extractStars:unsupportedImageType", ...
        "Unsupported image file type '%s'. Currently supported: %s.", ...
        extension, strjoin(supported, ", "));
end
end

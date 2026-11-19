function indexHandle = openIndexHandle(indexFileName)
% openIndexHandle  Open an index file for searching.
%
%   indexHandle = openIndexHandle(indexFileName) opens the index file
%   and returns a numeric handle for queryIndexStars and the other index
%   queries. Close it with closeIndexHandle. The large arrays of the
%   file are read on demand (see LazyIndexArray).
%
%   Input Arguments
%     indexFileName - Index file
%       character vector or string scalar
%
%   Output Arguments
%     indexHandle - Handle of the open index
%       positive integer scalar
%
%   Algorithm
%     Section 4.2 of PlateSolvingAlgorithm.md, what's inside an index
%     file.
%
%   Porting Notes
%     Takes the place of index_load (util/index.c). A wrapper around
%     indexCommand("open", ...); the rest of the solver goes through
%     these wrappers, not indexCommand.
%
%   See also closeIndexHandle, indexCommand, parseIndexFits.

indexHandle = indexCommand("open", indexFileName);

end

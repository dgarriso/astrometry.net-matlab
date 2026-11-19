function indexFiles = findIndexFiles(indexDirectories, indexFiles)
% findIndexFiles  List the index files to search, in the engine's order.
%
%   indexFiles = findIndexFiles(indexDirectories, indexFiles) returns
%   the files in indexFiles followed by every ".fits" file directly
%   inside each folder of indexDirectories, without duplicates.
%
%   The order matters: indexes are tried in this order (one at a time
%   when InParallel is false), so it decides which solution is found
%   first. It follows astrometry-engine's backend config file:
%     - explicit "index" lines are added first (indexFiles);
%     - "autoindex" then scans each "add_path" folder in order
%       (indexDirectories), skipping subfolders, sorts the full paths
%       and adds them in reverse sorted order.
%   So for add_path folders 5200, 4100 and 4200, the order is
%   index-5206-47 ... index-5200-00, then index-4119 ... index-4107,
%   then index-4219 ... index-4200.
%
%   Input Arguments
%     indexDirectories - Folders to scan
%       string array, in "add_path" order
%     indexFiles - Index files to put first
%       string array of file paths
%
%   Output Arguments
%     indexFiles - The index files
%       column string array of full paths
%       Duplicates are removed, keeping the first.
%
%   Algorithm
%     Section 4.3 of PlateSolvingAlgorithm.md, picking which index
%     files to search.
%
%   Porting Notes
%     Port of the "index" and "add_path"/"autoindex" handling of
%     astrometry-engine's config file, including
%     engine_autoindex_search_paths (solver/engine.c), whose comment
%     reads "add them in reverse order... (why?)".
%
%   See also solveField, readIndexScaleInfo.

% Each folder's files, sorted and then reversed, as autoindex adds them.
folderFiles = string.empty(0, 1);
for folder = indexDirectories
    listing = dir(fullfile(folder, "*.fits"));
    listing = listing(~[listing.isdir]);
    paths = sort(string(fullfile({listing.folder}, {listing.name})));
    folderFiles = [folderFiles; flip(paths(:))]; %#ok<AGROW>
end

% The explicit files first; a file listed twice keeps its first place.
indexFiles = unique([indexFiles(:); folderFiles], "stable");

end

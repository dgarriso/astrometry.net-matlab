function varargout = indexCommand(command, varargin)
% indexCommand  Open, query and close index files.
%
%   indexCommand keeps the open index files in a registry and runs one
%   command on them:
%     handle  = indexCommand("open", indexFileName)
%     matches = indexCommand("queryCode", handle, code, maxDist2)
%     result  = indexCommand("queryStars", handle, centerXYZ, r2)
%     results = indexCommand("queryStarsBatch", handle, centerXYZs, r2s)
%     tree    = indexCommand("codeTree", handle)
%     indexCommand("close", handle)
%   The rest of the solver calls it through openIndexHandle,
%   closeIndexHandle, queryIndexStars and queryIndexStarsBatch.
%   runQuadSearch takes the code tree with "codeTree" and calls
%   kdtreeRangeSearch on it directly for each quad, which is faster
%   than "queryCode".
%
%   "open" reads the index file with parseIndexFits (lazy mode) into the
%   first free slot of the registry and returns its 1-based number as
%   the handle. "close" frees the slot for reuse.
%
%   "queryCode" returns, for each quad whose code is within maxDist2
%   (squared distance) of code, a struct with fields quadNo, codeErr
%   (the squared distance), starIDs and starXYZ.
%
%   "queryStars" returns a struct with fields starXYZ, starID and sweep:
%   every index star within squared chord distance r2 of the unit
%   vector centerXYZ. "queryStarsBatch" does K such queries at once
%   (centerXYZs is K-by-3, r2s K-by-1) and returns a K-by-1 struct
%   array, element k the same as "queryStars" for query k.
%
%   "codeTree" returns the code tree as kdtreeRangeSearch takes it, with
%   the extra fields handle, codeD, quads and starsXYZ.
%
%   Algorithm
%     Sections 4.4 to 4.7 of PlateSolvingAlgorithm.md: the k-d tree,
%     range search and what a code query returns.
%
%   Porting Notes
%     Takes the place of index_load and index_close (util/index.c), of
%     the code-tree query in try_permutations (solver/solver.c) with
%     quadfile_get_stars and startree_get, and of startree_search_for
%     and startree_get_sweep as verification uses them
%     (solver/verify.c). The code and star trees are the index file's
%     own; nothing is rebuilt.
%
%   See also openIndexHandle, closeIndexHandle, queryIndexStars,
%   kdtreeRangeSearch, parseIndexFits.

persistent registry;
if isempty(registry)
    registry = {};
end

switch command
    case "open"
        [registry, indexHandle] = doOpen(registry, varargin{:});
        varargout{1} = indexHandle;

    case "queryCode"
        varargout{1} = doQueryCode(registry, varargin{:});

    case "queryStars"
        varargout{1} = doQueryStars(registry, varargin{:});

    case "queryStarsBatch"
        varargout{1} = doQueryStarsBatch(registry, varargin{:});

    case "codeTree"
        varargout{1} = doCodeTree(registry, varargin{:});

    case "close"
        registry = doClose(registry, varargin{:});

    otherwise
        error("indexCommand:unknownCommand", "Unknown indexCommand command '%s'.", command);
end

end

% =========================================================================
function [registry, indexHandle] = doOpen(registry, indexFileName)
% doOpen  Load an index into the first free registry slot.
%   [registry, indexHandle] = doOpen(registry, indexFileName) returns
%   the updated registry and the slot's number as the handle.

% The first free slot, or a new one at the end.
indexHandle = find(cellfun(@isempty, registry), 1);
if isempty(indexHandle)
    indexHandle = numel(registry) + 1;
end
% The large per-row arrays are read on demand (see LazyIndexArray); the
% tree structure arrays are read now.
entry = parseIndexFits(indexFileName, "lazy");
% Both search structs are built once here, not on every query. They
% share the entry's arrays and LazyIndexArray objects.
entry.codeTree = searchTree(entry, "code");
entry.starTree = searchTree(entry, "star");
registry{indexHandle} = entry;
end

% =========================================================================
function codeMatches = doQueryCode(registry, indexHandle, code, maxDist2)
% doQueryCode  The quads whose codes are near a code.
%   codeMatches = doQueryCode(registry, indexHandle, code, maxDist2)
%   runs the code-tree query of try_permutations (solver/solver.c), and
%   then quadfile_get_stars and startree_get for each match, as row
%   lookups into the quads and starsXYZ arrays.
entry = getEntry(registry, indexHandle, "queryCode");
if numel(code) ~= entry.codeD
    error("indexCommand:codeLength", ...
        "queryCode: code has %d elements, expected %d (matching this " + ...
        "index's own codekd tree dimensionality).", numel(code), entry.codeD);
end

[hitIds, hitDist2] = kdtreeRangeSearch(entry.codeTree, code, maxDist2);

n = numel(hitIds);
if n == 0
    codeMatches = struct("quadNo", {}, "codeErr", {}, "starIDs", {}, "starXYZ", {});
    return;
end

% Each hit's quad stars and their unit vectors (IDs are 0-based rows).
starIdCells = cell(n, 1);
starXyzCells = cell(n, 1);
for j = 1:n
    starIds = rowsOf(entry.quads, hitIds(j)+1);
    starIdCells{j} = starIds;
    starXyzCells{j} = rowsOf(entry.starsXYZ, starIds+1);
end
codeMatches = struct("quadNo", num2cell(hitIds), "codeErr", num2cell(hitDist2), ...
    "starIDs", starIdCells, "starXYZ", starXyzCells);
end

% =========================================================================
function result = doQueryStars(registry, indexHandle, fieldCenterXYZ, fieldR2)
% doQueryStars  The index stars within a radius of a point.
%   result = doQueryStars(registry, indexHandle, fieldCenterXYZ,
%   fieldR2) runs startree_search_for, as verification calls it
%   (solver/verify.c), and startree_get_sweep for each star, as row
%   lookups into the starsXYZ and sweep arrays.
entry = getEntry(registry, indexHandle, "queryStars");

[hitIds, ~] = kdtreeRangeSearch(entry.starTree, fieldCenterXYZ, fieldR2);

% Star IDs are 0-based rows of the star arrays.
result.starXYZ = rowsOf(entry.starsXYZ, hitIds+1);
result.starID = hitIds;
result.sweep = rowsOf(entry.sweep, hitIds+1);
end

% =========================================================================
function results = doQueryStarsBatch(registry, indexHandle, fieldCenterXYZs, fieldR2s)
% doQueryStarsBatch  doQueryStars for many points at once.
%   results = doQueryStarsBatch(registry, indexHandle, fieldCenterXYZs,
%   fieldR2s) walks the star tree for all K queries together, with
%   kdtreeRangeSearchBatch; element k is the same as doQueryStars for
%   query k.
entry = getEntry(registry, indexHandle, "queryStarsBatch");
nQueries = size(fieldCenterXYZs, 1);

[hitIds, ~, hitQuery] = kdtreeRangeSearchBatch(entry.starTree, fieldCenterXYZs, fieldR2s);

% kdtreeRangeSearchBatch sorts the hits by query, so each query's hits
% are one contiguous run; the rows of every hit are read in one call per
% array.
hitXyz = rowsOf(entry.starsXYZ, hitIds+1);
hitSweep = rowsOf(entry.sweep, hitIds+1);
hitCounts = accumarray(hitQuery, 1, [nQueries, 1]);
lastHit = cumsum(hitCounts);
firstHit = lastHit - hitCounts + 1;
results = repmat(struct("starXYZ", zeros(0, 3), "starID", zeros(0, 1), ...
    "sweep", zeros(0, 1)), nQueries, 1);
for k = 1:nQueries
    hitRows = (firstHit(k):lastHit(k))';
    results(k).starXYZ = hitXyz(hitRows, :);
    results(k).starID = hitIds(hitRows);
    results(k).sweep = hitSweep(hitRows, :);
end
end

% =========================================================================
function tree = doCodeTree(registry, indexHandle)
% doCodeTree  Everything a code lookup needs, for one index.
%   tree = doCodeTree(registry, indexHandle) is handed over once per
%   index, so runQuadSearch can call kdtreeRangeSearch directly for each
%   lookup; going through "queryCode" costs more than the tree walk.
%   quads and starsXYZ are the entry's own arrays or LazyIndexArray
%   objects.
entry = getEntry(registry, indexHandle, "codeTree");
tree = entry.codeTree;
tree.handle = indexHandle;
tree.codeD = entry.codeD;
tree.quads = entry.quads;
tree.starsXYZ = entry.starsXYZ;
end

% =========================================================================
function tree = searchTree(entry, treeName)
% searchTree  A tree as kdtreeRangeSearch takes it.
%   tree = searchTree(entry, treeName) has the fields kdtreeRangeSearch
%   and kdtreeRangeSearchBatch take, for the entry's code tree ("code")
%   or star tree ("star"). Its data field is the entry's own array or
%   LazyIndexArray object.
switch treeName
    case "code"
        tree = struct("data", entry.codes, "splitVal", entry.codeSplitVal, ...
            "splitDim", entry.codeSplitDim, "lr", entry.codeLr, "nInterior", entry.codeNinterior);
    case "star"
        tree = struct("data", entry.starsXYZ, "splitVal", entry.starSplitVal, ...
            "splitDim", entry.starSplitDim, "lr", entry.starLr, "nInterior", entry.starNinterior);
    otherwise
        error("indexCommand:unknownTree", "Unknown kd-tree '%s': use ""code"" or ""star"".", treeName);
end
end

% =========================================================================
function rowValues = rowsOf(array, rowIds)
% rowsOf  Rows of one of an entry's large per-row arrays.
%   rowValues = rowsOf(array, rowIds) reads the 1-based rows rowIds of
%   an in-memory matrix or a LazyIndexArray (same values either way).
if isnumeric(array)
    rowValues = array(rowIds, :);
elseif array.IsLoaded
    rowValues = array.Values(rowIds, :);
else
    rowValues = array.rows(rowIds);
end
end

% =========================================================================
function registry = doClose(registry, indexHandle)
% doClose  Free an open handle's registry slot.
getEntry(registry, indexHandle, "close"); % validates the handle is open
slot = round(indexHandle);
registry{slot} = [];
end

% =========================================================================
function entry = getEntry(registry, indexHandle, usage)
% getEntry  The registry entry of an open handle.
%   entry = getEntry(registry, indexHandle, usage) raises
%   indexCommand:badHandle, naming usage, if the handle is not open.
slot = round(indexHandle);
if slot < 1 || slot > numel(registry) || isempty(registry{slot})
    error("indexCommand:badHandle", "%s: handle %g is not open.", usage, indexHandle);
end
entry = registry{slot};
end

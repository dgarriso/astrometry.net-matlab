classdef LazyIndexArray < handle
    % LazyIndexArray  A large array of an index file, read on demand.
    %
    %   One of the four large per-row arrays of an index file (codes,
    %   quads, star positions or sweep numbers), read through a memory
    %   map of the file. Only the pages a search touches are read, and
    %   they live in the operating system's file cache, not in MATLAB's
    %   memory.
    %
    %   a = LazyIndexArray(file, extInfo, nCols, rawClass, scale, minValue)
    %   maps one extension of an open index file.
    %
    %   x = a.rows(r) returns rows r (any order, repeats allowed) as a
    %   numel(r)-by-NCols double matrix. For the k-d tree data, the
    %   stored integers are converted back to values as
    %   double(raw)./scale + minValue, exactly as parseIndexFits' "full"
    %   mode converts the whole array, so the values are identical.
    %
    %   Constructor Inputs
    %     file - The open index file
    %       LazyIndexFile object
    %     extInfo - The extension to map
    %       struct from parseIndexFits with fields dataStart (byte
    %       offset of row 1), naxis1 (bytes per row) and naxis2 (rows)
    %     nCols - Elements per row
    %       positive integer scalar
    %     rawClass - Stored element type
    %       character vector, such as 'uint16' or 'uint32'
    %     scale, minValue - Conversion of k-d tree data
    %       scalar and 1-by-nCols vector, or [] and [] for no conversion
    %
    %   The mapped arrays are kept for the MATLAB session, keyed by file
    %   and offset, so reopening an index (which happens once per depth
    %   range in a blind solve) reuses the map. X = m.Data.x is taken once
    %   and indexed directly; indexing m.Data.x on every access is about
    %   100 times slower. The data are read in the machine's own byte
    %   order, as the C code reads them.
    %
    %   IsLoaded is always false and Values always empty; callers check
    %   them for arrays that are in memory, which these never are.
    %
    %   Porting Notes
    %     Takes the place of the memory-mapped arrays of util/index.c
    %     and libkd/, which also read only the pages a search uses.
    %
    %   See also LazyIndexFile, parseIndexFits, indexCommand.

    properties (SetAccess = private)
        File            % LazyIndexFile: the index's open file
        DataStart       % byte offset of row 1
        NRows
        NCols           % elements per row
        RawClass        % 'uint16', 'uint32', 'uint8', ...
        BytesPerRow
        Scale = []      % [] = no dequantization
        Minval = []     % 1 x NCols, used with Scale
        Values = []     % never set (callers check IsLoaded/Values)
        IsLoaded = false
        Raw             % NCols x NRows raw integers, backed by the mapped file
    end

    methods
        function obj = LazyIndexArray(file, extInfo, nCols, rawClass, scale, minValue)
        % LazyIndexArray  Map the rows of one extension of an index file.
        %   See the class help for the arguments.
            obj.File = file;
            obj.DataStart = extInfo.dataStart;
            obj.NRows = extInfo.naxis2;
            obj.NCols = nCols;
            obj.RawClass = rawClass;
            obj.BytesPerRow = extInfo.naxis1;
            obj.Scale = scale;
            obj.Minval = minValue;
            obj.Raw = LazyIndexArray.mappedRaw(file.Name, extInfo.dataStart, rawClass, nCols, extInfo.naxis2);
        end

        function rowValues = rows(obj, rowIds)
        % rows  Rows rowIds as doubles, converted if the array has a scale.
            raw = obj.Raw(:, rowIds);
            if isempty(obj.Scale)
                rowValues = double(raw.');
            else
                rowValues = double(raw.')./obj.Scale + obj.Minval;
            end
        end

        function load(~)
        % load  Do nothing: every row is always available through the map.
        end
    end

    methods (Static)
        function raw = mappedRaw(fileName, dataStart, rawClass, nCols, nRows)
        % mappedRaw  The mapped array of one extension, cached for the
        %   session and keyed by file and offset.
            persistent cache
            if isempty(cache)
                cache = containers.Map(KeyType="char", ValueType="any");
            end
            key = sprintf("%s@%d", fileName, dataStart);
            if isKey(cache, key)
                entry = cache(key);
            else
                mapped = memmapfile(fileName, Offset=dataStart, ...
                    Format={rawClass, [nCols nRows], "x"}, Repeat=1);
                % A cell, not struct(): struct() with a memmapfile argument
                % dispatches to memmapfile's own struct method.
                entry = {mapped, mapped.Data.x};
                cache(key) = entry;
            end
            raw = entry{2};
        end
    end
end

classdef LazyIndexFile < handle
    % LazyIndexFile  An index file held open for its LazyIndexArray
    %   objects.
    %
    %   f = LazyIndexFile(name) opens the file name for reading. The
    %   LazyIndexArray objects of one index share it, and it is closed
    %   when the last of them is destroyed, that is, when the index is
    %   closed.
    %
    %   Properties
    %     Name - The file name
    %     Fid  - The file identifier, or -1 once closed
    %
    %   LazyIndexFile:openFailed is raised if the file cannot be opened.
    %
    %   See also LazyIndexArray, parseIndexFits.

    properties (SetAccess = private)
        Name
        Fid = -1
    end

    methods
        function obj = LazyIndexFile(name)
        % LazyIndexFile  Open the index file name for reading.
            obj.Name = name;
            [obj.Fid, reason] = fopen(name, "r");
            if obj.Fid < 0
                error("LazyIndexFile:openFailed", "Could not open '%s': %s", name, reason);
            end
        end

        function delete(obj)
        % delete  Close the file when the object is destroyed.
            if obj.Fid >= 0
                fclose(obj.Fid);
                obj.Fid = -1;
            end
        end
    end
end

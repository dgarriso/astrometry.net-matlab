function closeIndexHandle(indexHandle)
% closeIndexHandle  Close an index opened by openIndexHandle.
%
%   closeIndexHandle(indexHandle) closes the index and frees its handle
%   for reuse.
%
%   Input Arguments
%     indexHandle - Handle of the open index
%       positive integer scalar, from openIndexHandle
%
%   Porting Notes
%     Takes the place of index_close (util/index.c). A wrapper around
%     indexCommand("close", ...).
%
%   See also openIndexHandle, indexCommand.

indexCommand("close", indexHandle);

end

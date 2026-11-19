function logSolver(fileID, userLevel, msgLevel, msg)
% logSolver  Write a message to the solver log at a log level.
%
%   logSolver(fileID, userLevel, msgLevel, msg) writes msg, with a
%   newline, to fileID if userLevel >= msgLevel, and otherwise does
%   nothing. The levels are astrometry.net's own (util/log.h), so each
%   ported logmsg, logerr or logverb call keeps the C code's level and
%   the log can be compared line by line with solve-field's:
%     0  LOG_NONE   nothing
%     1  LOG_ERROR  errors (logerr)
%     2  LOG_MSG    important messages (logmsg)
%     3  LOG_VERB   verbose messages (logverb)
%   LOG_ALL (4, logdebug) is not ported.
%
%   Input Arguments
%     fileID - Where to write
%       file identifier from fopen, or 1 for the Command Window
%       solveField opens the log file and closes it when it returns.
%     userLevel - Level asked for
%       integer scalar (solveField's Verbose)
%     msgLevel - Level of this message
%       integer scalar
%     msg - The message
%       string scalar or character vector, without a trailing newline
%
%   Porting Notes
%     Takes the place of logmsg, logerr and logverb (util/log.c).
%
%   See also solveField, solverEngine.

if userLevel >= msgLevel
    fprintf(fileID, "%s\n", msg);
end

end

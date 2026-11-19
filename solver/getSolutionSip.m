function sip = getSolutionSip(matchObj)
% getSolutionSip  The solution of a match as a TAN-SIP WCS.
%
%   sip = getSolutionSip(matchObj) returns the match's SIP solution if
%   it has one, and otherwise its TAN solution wrapped as a sip_t with
%   no distortion terms (every order and coefficient 0), so a caller
%   can treat both cases the same way.
%
%   Input Arguments
%     matchObj - A match
%       MatchObj struct with fields sip (a sip_t, or []) and wcs (a
%       tan_t)
%
%   Output Arguments
%     sip - The solution
%       sip_t struct
%
%   Porting Notes
%     Port of sip_wrap_tan (util/sip.c) and of the "if (mo->sip) ...
%     else sip_wrap_tan(...)" choice the .wcs and .corr writers make.
%
%   See also solveField, writeWcsFile, writeCorrFile.

if ~isempty(matchObj.sip)
    sip = matchObj.sip;
else
    sip.wcstan = matchObj.wcs;
    sip.a_order = 0;
    sip.b_order = 0;
    sip.ap_order = 0;
    sip.bp_order = 0;
    sip.a = 0;
    sip.b = 0;
    sip.ap = 0;
    sip.bp = 0;
end

end

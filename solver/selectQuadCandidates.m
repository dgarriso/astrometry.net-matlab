function quadCandidates = selectQuadCandidates(A, B, eligibleStars, numToAdd)
% selectQuadCandidates  List the quads that one backbone can form.
%
%   quadCandidates = selectQuadCandidates(A, B, eligibleStars, numToAdd)
%   lists every quad with backbone (A, B) and numToAdd more stars from
%   eligibleStars, one quad per row, in the star order the C solver
%   tries them in.
%
%   The rows are nchoosek(eligibleStars, numToAdd). Within a row the
%   order matters, since the code is built from the stars in that
%   order. If every extra star is less than B, the extras stay in
%   ascending order. If any is greater than B, the quad was formed when
%   its largest star was the newest star admitted, and the C solver
%   puts that star in the first extra slot (C), so the row's maximum
%   moves to the front and the others stay ascending.
%
%   Input Arguments
%     A, B - The backbone stars
%       1-based field star indices
%     eligibleStars - Stars that passed checkQuadInbox
%       column vector of 1-based field star indices, ascending
%     numToAdd - Stars to add to the backbone
%       positive integer scalar (stars per quad minus 2)
%
%   Output Arguments
%     quadCandidates - The quads
%       nchoosek(numel(eligibleStars), numToAdd)-by-(2+numToAdd) double
%       Each row is [A B C ...], 1-based.
%
%   Algorithm
%     Section 3.6 of PlateSolvingAlgorithm.md, the star-count loop.
%
%   Porting Notes
%     Port of add_stars (solver/solver.c), with its recursion replaced
%     by nchoosek, and of the order in which solver_run places the
%     newest star. The order was checked against the C solver's
%     "trying quad" log lines.
%
%   See also checkQuadInbox, computeQuadCode, runQuadSearch.

nEligible = numel(eligibleStars);
if nEligible < numToAdd
    quadCandidates = zeros(0, 2 + numToAdd);
    return;
end

combos = nchoosek(eligibleStars, numToAdd);

% Move the row maximum to the front whenever it exceeds B (see the help
% above): solver_run puts the newest star, the row's maximum in that
% case, in the first extra slot.
if numToAdd > 1
    needsReorder = combos(:, end) > B;
    combos(needsReorder, :) = [combos(needsReorder, end), combos(needsReorder, 1:end-1)];
end

quadCandidates = [repmat([A, B], size(combos, 1), 1), combos];

end

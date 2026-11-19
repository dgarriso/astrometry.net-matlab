function survivors = permuteQuadCode(codes, cxLessThanDx, meanXBelowHalf, codeTolerance)
% permuteQuadCode  Try every order of a quad's C, D and E stars.
%
%   survivors = permuteQuadCode(codes, cxLessThanDx, meanXBelowHalf,
%   codeTolerance) reorders the extra stars of each code in every
%   possible way and keeps the orders an index of this kind could hold.
%   An index built with CXDX stores only codes whose stars are sorted
%   by x, and with CXDXLT1 also only codes whose mean x is at most 0.5,
%   so other orders cannot match and are dropped:
%     - with cxLessThanDx, consecutive extras' x values must not
%       decrease by more than 1.5*codeTolerance;
%     - with cxLessThanDx and meanXBelowHalf, the running mean of x must
%       stay at most 0.5 + 1.5*codeTolerance at every prefix.
%   meanXBelowHalf alone does nothing, as in the C code.
%
%   Input Arguments
%     codes - The codes
%       struct from computeQuadCode
%     cxLessThanDx, meanXBelowHalf - The index's CXDX and CXDXLT1 flags
%       logical scalars (see readIndexScaleInfo)
%     codeTolerance - Matching distance for quad codes
%       scalar (solveField's CodeTolerance)
%
%   Output Arguments
%     survivors - The orders kept
%       struct of arrays with one row per kept (code, order) pair:
%       quadRow, parityFlipped, backboneSwapped
%                As in codes.
%       stars    The quad's stars, extras in this order.
%       code     The code, in the same order: ready to look up in the
%                index.
%
%   Algorithm
%     Section 3.4 of PlateSolvingAlgorithm.md, extras ordering.
%
%   Porting Notes
%     Port of try_permutations (solver/solver.c). The C code recurses
%     and stops early on an order that fails; this generates every order
%     with perms (at most 3! = 6) and then filters them. Checking every
%     prefix of the running mean gives the same result as the C code's
%     check at each level of the recursion.
%
%   See also computeQuadCode, runQuadSearch.

nCodes = size(codes.stars, 1);
starsPerQuad = size(codes.stars, 2);
nExtra = starsPerQuad - 2;
codeDims = 2*nExtra;

survivors.quadRow = zeros(0, 1);
survivors.stars = zeros(0, starsPerQuad);
survivors.code = zeros(0, codeDims);
survivors.parityFlipped = false(0, 1);
survivors.backboneSwapped = false(0, 1);

if nCodes == 0
    return;
end

permutations = perms(1:nExtra); % nExtra! rows, at most 6 (DQMAX = 5)
nPerms = size(permutations, 1);

% The code columns of each order: extra star k's x and y are columns
% 2k-1 and 2k.
codeCols = zeros(nPerms, codeDims);
codeCols(:, 1:2:end) = 2*permutations - 1;
codeCols(:, 2:2:end) = 2*permutations;

margin = 1.5*codeTolerance;

% At most 6 orders: loop over them, and filter all the codes at once in
% each.
allQuadRow = cell(nPerms, 1);
allStars = cell(nPerms, 1);
allCode = cell(nPerms, 1);
allParityFlipped = cell(nPerms, 1);
allBackboneSwapped = cell(nPerms, 1);

for p = 1:nPerms
    extraStarCols = 2 + permutations(p, :);

    permStars = codes.stars;
    permStars(:, 3:end) = codes.stars(:, extraStarCols);
    permCode = codes.code(:, codeCols(p, :));

    % The CXDX and CXDXLT1 tests (see the help).
    keep = true(nCodes, 1);
    if cxLessThanDx
        xCols = permCode(:, 1:2:end); % the extras' x values, in this order
        if nExtra > 1
            keep = keep & all(xCols(:, 1:end-1) <= xCols(:, 2:end) + margin, 2);
        end
        if meanXBelowHalf
            cumMeanX = cumsum(xCols, 2)./(1:nExtra);
            keep = keep & all(cumMeanX <= 0.5 + margin, 2);
        end
    end

    allQuadRow{p} = codes.quadRow(keep);
    allStars{p} = permStars(keep, :);
    allCode{p} = permCode(keep, :);
    allParityFlipped{p} = codes.parityFlipped(keep);
    allBackboneSwapped{p} = codes.backboneSwapped(keep);
end

survivors.quadRow = vertcat(allQuadRow{:});
survivors.stars = vertcat(allStars{:});
survivors.code = vertcat(allCode{:});
survivors.parityFlipped = vertcat(allParityFlipped{:});
survivors.backboneSwapped = vertcat(allBackboneSwapped{:});

end

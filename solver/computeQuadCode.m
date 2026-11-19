function codes = computeQuadCode(fieldX, fieldY, quads, starsPerQuad, parity)
% computeQuadCode  Compute the codes of quads.
%
%   codes = computeQuadCode(fieldX, fieldY, quads, starsPerQuad, parity)
%   computes the code of each quad: the positions of its C, D and E
%   stars in the frame where A is (0, 0) and B is (1, 1). Each quad
%   gives up to four codes, from two independent choices:
%     - Parity: the code as computed, and (with parity "both") its
%       mirror image, with x and y swapped for each star.
%     - Backbone order: [A B ...] with the code as computed, and
%       [B A ...] with each coordinate c replaced by 1 - c. Both are
%       always tried.
%   The order of the C, D and E stars is varied later, by
%   permuteQuadCode.
%
%   Input Arguments
%     fieldX, fieldY - Field star positions
%       N-by-1 double, in pixels
%     quads - The quads
%       M-by-starsPerQuad matrix of 1-based field star indices, one quad
%       [A B C ...] per row
%     starsPerQuad - Stars per quad
%       integer scalar, 3 to 5
%     parity - Parities to try
%       "both" | "pos" | "neg" (solveField's Parity)
%
%   Output Arguments
%     codes - The codes
%       struct of arrays with one row per code (up to 4*M rows):
%       quadRow          The row of quads the code came from.
%       stars            The quad's stars, [A B ...] or [B A ...].
%       code             The code, 2*(starsPerQuad - 2) values.
%       parityFlipped    true for the mirror-image code.
%       backboneSwapped  true if stars is [B A ...].
%
%   Algorithm
%     Sections 3.3 and 3.4 of PlateSolvingAlgorithm.md: the geometric
%     construction and canonicalization.
%
%   Porting Notes
%     Port of try_all_codes and try_all_codes_2 (solver/solver.c) and
%     quad_flip_parity (solver/quad-utils.c). The rotation of each
%     backbone comes from checkQuadScale, computed once per distinct
%     (A, B) pair rather than once per quad.
%
%   See also permuteQuadCode, checkQuadScale, runQuadSearch.

nQuads = size(quads, 1);
codeDims = (starsPerQuad - 2)*2;
nExtra = starsPerQuad - 2;

codes.quadRow = zeros(0, 1);
codes.stars = zeros(0, starsPerQuad);
codes.code = zeros(0, codeDims);
codes.parityFlipped = false(0, 1);
codes.backboneSwapped = false(0, 1);

if nQuads == 0
    return;
end

A = quads(:, 1);
B = quads(:, 2);

% cosTheta and sinTheta once per distinct (A,B) pair, not per row: many
% quads share a backbone. checkQuadScale is called with unbounded limits,
% so scaleOk is always true; only the rotation is used.
[abPairs, ~, pairId] = unique([A, B], "rows");
nPairs = size(abPairs, 1);
cosThetaByPair = zeros(nPairs, 1);
sinThetaByPair = zeros(nPairs, 1);
for p = 1:nPairs
    pairInfo = checkQuadScale(fieldX, fieldY, abPairs(p, 1), abPairs(p, 2), -Inf, Inf);
    cosThetaByPair(p) = pairInfo.costheta;
    sinThetaByPair(p) = pairInfo.sintheta;
end
cosTheta = cosThetaByPair(pairId);
sinTheta = sinThetaByPair(pairId);

% Put every extra star of every row into its (A,B) frame at once:
% checkQuadInbox's transform, inline because that function takes a flat
% list of candidates, not a matrix of quads.
starAX = fieldX(A);
starAY = fieldY(A);
normalCode = zeros(nQuads, codeDims);
for k = 1:nExtra
    extraStar = quads(:, 2+k);
    dx = fieldX(extraStar) - starAX;
    dy = fieldY(extraStar) - starAY;
    normalCode(:, 2*k-1) = dx.*cosTheta + dy.*sinTheta;
    normalCode(:, 2*k) = -dx.*sinTheta + dy.*cosTheta;
end

% The mirror-image code is made only for the parities asked for.
switch parity
    case "pos"
        parityCodes = {normalCode};
        parityFlags = false;
    case "neg"
        parityCodes = {quadFlipParity(normalCode)};
        parityFlags = true;
    case "both"
        parityCodes = {normalCode, quadFlipParity(normalCode)};
        parityFlags = [false, true];
    otherwise
        error("computeQuadCode:badParity", ...
            "Parity must be ""pos"", ""neg"" or ""both"", not ""%s"".", parity);
end

starsUnswapped = quads;
starsSwapped = quads;
starsSwapped(:, [1 2]) = quads(:, [2 1]);

% For each parity, two blocks of codes: the backbone as given ([A B ...])
% and swapped ([B A ...], each coordinate c becoming 1 - c).
quadRowBase = (1:nQuads)';
blocks = struct("quadRow", {}, "stars", {}, "code", {}, "parityFlipped", {}, "backboneSwapped", {});
for c = 1:numel(parityCodes)
    codeBlock = parityCodes{c};
    flipped = parityFlags(c);
    blocks(end+1) = struct("quadRow", quadRowBase, "stars", starsUnswapped, ...
        "code", codeBlock, "parityFlipped", repmat(flipped, nQuads, 1), ...
        "backboneSwapped", false(nQuads, 1)); %#ok<AGROW>
    blocks(end+1) = struct("quadRow", quadRowBase, "stars", starsSwapped, ...
        "code", 1 - codeBlock, "parityFlipped", repmat(flipped, nQuads, 1), ...
        "backboneSwapped", true(nQuads, 1)); %#ok<AGROW>
end

codes.quadRow = vertcat(blocks.quadRow);
codes.stars = vertcat(blocks.stars);
codes.code = vertcat(blocks.code);
codes.parityFlipped = vertcat(blocks.parityFlipped);
codes.backboneSwapped = vertcat(blocks.backboneSwapped);

end

function flippedCode = quadFlipParity(code)
% quadFlipParity  Mirror a code by swapping x and y of each star.
%   flippedCode = quadFlipParity(code) swaps CX and CY, DX and DY, and
%   so on, for every row of code.
%
%   Port of quad_flip_parity (solver/quad-utils.c).
codeDims = size(code, 2);
flippedCode = zeros(size(code));
for i = 1:2:codeDims
    flippedCode(:, i) = code(:, i+1);
    flippedCode(:, i+1) = code(:, i);
end
end

function sipOut = fitSipWcs(starXYZ, fieldXY, weights, tanInput, sipOrder, invOrder)
% fitSipWcs  Fit a TAN-SIP WCS to matched star positions.
%
%   sipOut = fitSipWcs(starXYZ, fieldXY, weights, tanInput, sipOrder,
%   invOrder) fits SIP distortion terms of order sipOrder, and their
%   inverse of order invOrder, starting from the TAN WCS tanInput, with
%   CRPIX fixed. It is two pairs of linear least-squares fits:
%     1. Forward terms: project the stars onto the plane tangent at
%        tanInput's CRVAL, and fit polynomials in the pixel offsets
%        from CRPIX (u^p v^q) to the projected x and y. The constant and
%        linear terms give the shift and the new CD; the rest, unmixed
%        with the inverse of CD, are the A and B terms.
%     2. Inverse terms: take a 10*(invOrder+1)-square grid of pixel
%        offsets over the image, apply the A and B terms to it, and fit
%        the AP and BP terms that undo them.
%     3. Move CRVAL by the fitted shift (converted to pixels through the
%        inverse terms), rotating CD to match, with CRPIX fixed.
%   Each pair of fits shares one design matrix and is solved with one
%   mldivide, as GSL's gslutils_solve_leastsquares_v solves both
%   right-hand sides with one QR factorization.
%
%   Input Arguments
%     starXYZ - Sky positions
%       N-by-3 double, unit vectors
%     fieldXY - Pixel positions
%       N-by-2 double, in the same order
%     weights - Weight of each pair
%       N-by-1 double, or [] for equal weights
%       Rows are multiplied by the weight itself, not its square root,
%       as in the C code. Pairs of weight 0 are dropped.
%     tanInput - The starting TAN WCS
%       tan_t struct; its CRPIX and image size are kept
%     sipOrder - Order of the A and B terms
%       integer scalar; 0 is raised to 1
%     invOrder - Order of the AP and BP terms
%       integer scalar
%
%   Output Arguments
%     sipOut - The fit
%       sip_t struct with fields wcstan, a_order, b_order, ap_order,
%       bp_order, a, b, ap and bp ((order+1)-by-(order+1); a(p+1, q+1)
%       is the C code's a[p][q])
%       With fewer pairs than terms, or no star that projects, sipOut
%       is tanInput with zero SIP terms, as the C code leaves it.
%
%   Algorithm
%     Section 6.5 of PlateSolvingAlgorithm.md, fitting the SIP terms:
%     the forward fit and the inverse fit.
%
%   Porting Notes
%     Port of fit_sip_wcs and wcs_shift (util/fit-wcs.c) and
%     sip_compute_inverse_polynomials (util/sip-utils.c), with doshift
%     1, the only value tweak2 passes. The C code returns an error in
%     the two cases above, which tweak2 ignores; this returns without
%     an error, since raising one would stop solves that solve-field
%     completes.
%
%     Known divergence: the design matrix holds raw powers of the pixel
%     offsets, so its condition number grows with sipOrder (about 1e10
%     at order 3, 1e13 to 1e14 at order 4, 1e17 at order 5). mldivide
%     (QR with column pivoting) and GSL (QR without pivoting) agree to
%     machine precision up to order 3; from order 4 on, their rounding
%     differs, and the WCS can differ from solve-field's by up to about
%     0.1 pixel on the same matches (README.md, Known differences).
%
%   See also refineSipWcs, fitTanWcs, evalSipPoly.

if sipOrder < 1
    sipOrder = 1;
end

nStars = size(starXYZ, 1);
nTerms = (sipOrder + 1)*(sipOrder + 2)/2;

sipOut.wcstan = tanInput;
sipOut.a_order = sipOrder;
sipOut.b_order = sipOrder;
sipOut.ap_order = invOrder;
sipOut.bp_order = invOrder;
% The C code zeroes sipout before either early return below, so a failed
% fit returns tanInput unchanged with zero SIP terms.
sipOut.a = zeros(sipOrder + 1);
sipOut.b = zeros(sipOrder + 1);
sipOut.ap = zeros(invOrder + 1);
sipOut.bp = zeros(invOrder + 1);

% Fewer pairs than terms. The C code returns an error here; tweak2
% ignores it and continues with this TAN-only sipOut, so return it rather
% than raising an error.
if nStars < nTerms
    return;
end

% -- Forward-fit design matrix over the pixel offsets from CRPIX, for the
% stars that project and have a nonzero weight. A zero-weight row would
% be an all-zero equation, so dropping it changes nothing.
u = fieldXY(:, 1) - tanInput.crpix(1);
v = fieldXY(:, 2) - tanInput.crpix(2);

crvalXyz = radecToXyz(tanInput.crval(1), tanInput.crval(2));
[xy, projOk] = projectToTangentPlane(starXYZ, crvalXyz, true);

good = projOk;
if ~isempty(weights)
    good = good & (weights ~= 0);
end
goodIds = find(good);
if isempty(goodIds)
    return; % C: ERROR("No stars projected...") and return -1, as above
end

if isempty(weights)
    w = ones(numel(goodIds), 1);
else
    w = weights(goodIds);
end
uG = u(goodIds);
vG = v(goodIds);
% The targets: each star's tangent-plane position, in degrees, weighted.
targetX = w.*rad2deg(xy(goodIds, 1));
targetY = w.*rad2deg(xy(goodIds, 2));

% Column order (p,q): (0,0); (1,0), (0,1); (2,0), (1,1), (0,2); ... The
% same order as the coefficients are read out below, and as the C code.
designA = zeros(numel(goodIds), nTerms);
j = 1;
for order = 0:sipOrder
    for q = 0:order
        p = order - q;
        designA(:, j) = w.*(uG.^p).*(vG.^q);
        j = j + 1;
    end
end

% Both fits share the design matrix, and one mldivide solves them.
solution = designA\[targetX, targetY];
solX = solution(:, 1);
solY = solution(:, 2);

% The constant terms are the shift, and the linear terms the new CD.
sipOut.wcstan.cd(1, 1) = solX(2);
sipOut.wcstan.cd(1, 2) = solX(3);
sipOut.wcstan.cd(2, 1) = solY(2);
sipOut.wcstan.cd(2, 2) = solY(3);
shiftX = solX(1);
shiftY = solY(1);

% Closed-form 2x2 inverse, as invert_2by2_arr (util/mathutil.c);
% cd(i,j) is the C code's cd[i-1][j-1].
cdMatrix = sipOut.wcstan.cd;
cdDet = cdMatrix(1, 1)*cdMatrix(2, 2) - cdMatrix(1, 2)*cdMatrix(2, 1);
cdInverse = [cdMatrix(2, 2), -cdMatrix(1, 2); -cdMatrix(2, 1), cdMatrix(1, 1)]/cdDet;

% Every term, unmixed with the inverse of CD, gives the A and B terms.
a = zeros(sipOrder + 1, sipOrder + 1);
b = zeros(sipOrder + 1, sipOrder + 1);
j = 1;
for order = 0:sipOrder
    for q = 0:order
        p = order - q;
        a(p+1, q+1) = cdInverse(1, 1)*solX(j) + cdInverse(1, 2)*solY(j);
        b(p+1, q+1) = cdInverse(2, 1)*solX(j) + cdInverse(2, 2)*solY(j);
        j = j + 1;
    end
end
% The shift and linear terms are in CD now; zero them in the SIP terms,
% as the C code does.
a(1, 1) = 0;
a(1, 2) = 0;
a(2, 1) = 0;
b(1, 1) = 0;
b(1, 2) = 0;
b(2, 1) = 0;
sipOut.a = a;
sipOut.b = b;

% -- Inverse fit (sip_compute_inverse_polynomials): apply the A and B
% terms to a regular grid of pixel offsets from CRPIX, and fit AP and BP
% to undo them. The order of the rows doesn't matter to a least-squares
% fit, so the grid is built at once instead of in the C code's loop.
invSipOrder = invOrder;
nGridU = 10*(invSipOrder + 1);
nGridV = nGridU;
minU = -tanInput.crpix(1);
maxU = sipOut.wcstan.imagew - tanInput.crpix(1);
minV = -tanInput.crpix(2);
maxV = sipOut.wcstan.imageh - tanInput.crpix(2);

gridIdsU = (0:nGridU-1)';
gridIdsV = (0:nGridV-1)';
uGrid = gridIdsU*(maxU - minU)/(nGridU - 1) + minU;
vGrid = gridIdsV*(maxV - minV)/(nGridV - 1) + minV;
[gridU, gridV] = ndgrid(uGrid, vGrid);
uFlat = gridU(:);
vFlat = gridV(:);

fUV = evalSipPoly(sipOut.a, sipOut.a_order, uFlat, vFlat);
gUV = evalSipPoly(sipOut.b, sipOut.b_order, uFlat, vFlat);
distortedU = uFlat + fUV;
distortedV = vFlat + gUV;

% Fit AP and BP so that, applied to the distorted grid, they give back the
% grid. The columns are in the order p outer, q inner, as in the C code
% (not the forward fit's order).
nInvTerms = (invSipOrder + 1)*(invSipOrder + 2)/2;
designInv = zeros(numel(uFlat), nInvTerms);
j = 1;
for p = 0:invSipOrder
    for q = 0:invSipOrder
        if p + q > invSipOrder
            continue;
        end
        designInv(:, j) = (distortedU.^p).*(distortedV.^q);
        j = j + 1;
    end
end
invSolution = designInv\[-fUV, -gUV];
invSolX = invSolution(:, 1);
invSolY = invSolution(:, 2);

ap = zeros(invSipOrder + 1, invSipOrder + 1);
bp = zeros(invSipOrder + 1, invSipOrder + 1);
j = 1;
for p = 0:invSipOrder
    for q = 0:invSipOrder
        if p + q > invSipOrder
            continue;
        end
        ap(p+1, q+1) = invSolX(j);
        bp(p+1, q+1) = invSolY(j);
        j = j + 1;
    end
end
sipOut.ap = ap;
sipOut.bp = bp;

% The fitted shift in pixels (through the inverse terms): move the tangent
% point by it, keeping CRPIX.
sU = cdInverse(1, 1)*shiftX + cdInverse(1, 2)*shiftY;
sV = cdInverse(2, 1)*shiftX + cdInverse(2, 2)*shiftY;
pixShiftU = sU + evalSipPoly(sipOut.ap, sipOut.ap_order, sU, sV);
pixShiftV = sV + evalSipPoly(sipOut.bp, sipOut.bp_order, sU, sV);
sipOut.wcstan = wcsShiftLocal(sipOut.wcstan, -pixShiftU, -pixShiftV);

end

% =========================================================================
function wcs = wcsShiftLocal(wcs, shiftX, shiftY)
% wcsShiftLocal  Move the tangent point by a pixel offset.
%   wcs = wcsShiftLocal(wcs, shiftX, shiftY) moves CRVAL to the sky
%   position of CRPIX + (shiftX, shiftY), keeping CRPIX. North changes
%   slightly when the tangent point moves, so CD is rotated by the
%   change in RA times sin(new Dec).
%
%   Port of wcs_shift (util/fit-wcs.c).
crpixX = wcs.crpix(1);
crpixY = wcs.crpix(2);
crvalRa = wcs.crval(1);

% CRVAL becomes the sky position of the old CRPIX under the shifted WCS.
wcs.crpix = [crpixX+shiftX, crpixY+shiftY];
crvalXyz = projectPixelToXyzTan([crpixX, crpixY], wcs);
[newCrvalRa, newCrvalDec] = xyzToRadec(crvalXyz);
wcs.crpix = [crpixX, crpixY];

wcs.crval = [newCrvalRa, newCrvalDec];
% Rotate CD by the change in RA times sin(Dec), as north turns.
theta = -deg2rad(newCrvalRa - crvalRa)*sin(deg2rad(newCrvalDec));
sinTheta = sin(theta);
cosTheta = cos(theta);

cdMatrix = wcs.cd;
wcs.cd = [cosTheta*cdMatrix(1, 1)-sinTheta*cdMatrix(1, 2), sinTheta*cdMatrix(1, 1)+cosTheta*cdMatrix(1, 2); ...
          cosTheta*cdMatrix(2, 1)-sinTheta*cdMatrix(2, 2), sinTheta*cdMatrix(2, 1)+cosTheta*cdMatrix(2, 2)];
end

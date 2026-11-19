function fitResults = fitTanWcsBatch(starXYZ, fieldXY, field)
% fitTanWcsBatch  fitTanWcs and computeFieldCenterAndRadius for many
%   quads at once.
%
%   fitResults = fitTanWcsBatch(starXYZ, fieldXY, field) fits a TAN WCS
%   to each quad and computes its field center and radius, with results
%   identical to calling fitTanWcs and computeFieldCenterAndRadius once
%   per quad. runQuadSearch fits all the matches of one new star at
%   once with it: about 1.5-1.8 us per fit from 300 fits up, against
%   46 us one at a time.
%
%   To give identical results, the arithmetic follows the scalar code
%   step by step, and where that code calls BLAS or a builtin, this
%   reproduces that builtin's rounding:
%     - w' * X (the weighted means, w = ones) adds its rows pairwise:
%       (r1+r2)+(r3+r4) for 4 rows, r1+(r2+r3) for 3 rows;
%     - sum over a column, X' * Y, and a row times a 3-vector add in
%       order;
%     - norm(v) equals vecnorm; svd and V*U' equal pagesvd and
%       pagemtimes for each page.
%   Quads the vectorized code does not cover (other than 3 or 4 stars
%   per quad, a centroid or CRVAL at a pole, a star behind the tangent
%   plane, or any non-finite value) are fitted with the scalar
%   functions themselves.
%
%   Input Arguments
%     starXYZ - Sky positions of each quad's stars
%       D-by-3-by-N double, unit vectors (D stars per quad)
%     fieldXY - Pixel positions of each quad's stars
%       D-by-2-by-N double
%     field - The field
%       struct from preprocessField (uses fieldMinX, fieldMaxX,
%       fieldMinY and fieldMaxY)
%
%   Output Arguments
%     fitResults - One fit per quad, quad j in page or column j
%       struct with these fields:
%       cd (2-by-2-by-N), crpix (2-by-N), crval (2-by-N)
%                       The TAN WCS.
%       scale (1-by-N)  As fitTanWcs returns it, in degrees per pixel.
%       center (3-by-N), radius (1-by-N), radiusDeg (1-by-N)
%                       As computeFieldCenterAndRadius returns them.
%
%   Algorithm
%     Sections 6.2 and 5.6 of PlateSolvingAlgorithm.md: the initial
%     fit and matching radius.
%
%   Porting Notes
%     A batched form of fit_tan_wcs_solve (util/fit-wcs.c) and
%     set_center_and_radius (solver/solver.c); the C code fits one quad
%     at a time.
%
%   See also fitTanWcs, computeFieldCenterAndRadius, runQuadSearch.

starsPerQuad = size(starXYZ, 1);
nFits = size(starXYZ, 3);
fitResults.cd = zeros(2, 2, nFits);
fitResults.crpix = zeros(2, nFits);
fitResults.crval = zeros(2, nFits);
fitResults.scale = zeros(1, nFits);
fitResults.center = zeros(3, nFits);
fitResults.radius = zeros(1, nFits);
fitResults.radiusDeg = zeros(1, nFits);
if nFits == 0
    return;
end
if starsPerQuad ~= 3 && starsPerQuad ~= 4
    fitResults = scalarFits(fitResults, starXYZ, fieldXY, field, 1:nFits);
    return;
end

starX = reshape(starXYZ(:, 1, :), starsPerQuad, nFits);
starY = reshape(starXYZ(:, 2, :), starsPerQuad, nFits);
starZ = reshape(starXYZ(:, 3, :), starsPerQuad, nFits);
fieldX = reshape(fieldXY(:, 1, :), starsPerQuad, nFits);
fieldY = reshape(fieldXY(:, 2, :), starsPerQuad, nFits);

% Each step below is the scalar fitTanWcs step named, for every quad.
% Step 1: the pixel centroid (fieldCenter), subtracted.
fieldCenterX = wMean(fieldX, starsPerQuad);
fieldCenterY = wMean(fieldY, starsPerQuad);
fieldRelX = fieldX - fieldCenterX;
fieldRelY = fieldY - fieldCenterY;
% Step 2: the star centroid (starCenter), normalized ...
starCenterX = wMean(starX, starsPerQuad);
starCenterY = wMean(starY, starsPerQuad);
starCenterZ = wMean(starZ, starsPerQuad);
centerNorm = vecnorm([starCenterX; starCenterY; starCenterZ], 2, 1);
rx = starCenterX./centerNorm;
ry = starCenterY./centerNorm;
rz = starCenterZ./centerNorm;

% ... and projectToTangentPlane's general branch (r(3) strictly inside
% (-1, 1)).
sDotR = (starX.*rx + starY.*ry) + starZ.*rz;
etaX = -ry;
etaY = rx;
etaNorm = hypot(etaX, etaY);
etaX = etaX./etaNorm;
etaY = etaY./etaNorm;
xiX = -rz.*etaY;
xiY = rz.*etaX;
xiZ = rx.*etaY - ry.*etaX;
projX = (starX.*etaX + starY.*etaY)./sDotR;
projY = ((starX.*xiX + starY.*xiY) + starZ.*xiZ)./sDotR;

% Step 3: the projected centroid (projCenter), subtracted.
projCenterX = wMean(projX, starsPerQuad);
projCenterY = wMean(projY, starsPerQuad);
projX = projX - projCenterX;
projY = projY - projCenterY;

% Step 4: the cross-covariance; the SVD and R = V*U' below.
covariance = zeros(2, 2, nFits);
covariance(1, 1, :) = sum(fieldRelX.*projX, 1);
covariance(1, 2, :) = sum(fieldRelX.*projY, 1);
covariance(2, 1, :) = sum(fieldRelY.*projX, 1);
covariance(2, 2, :) = sum(fieldRelY.*projY, 1);

% Quads the vectorized steps do not cover go to the scalar functions (see
% the help); so does a quad whose CRVAL turns out to be at a pole, below.
fallback = rz >= 1.0 | rz <= -1.0 | any(~(sDotR > 0), 1) | ...
    any(~isfinite(reshape(covariance, 4, nFits)), 1);
ok = ~fallback;
if any(ok)
    [U, ~, V] = pagesvd(covariance(:, :, ok));
    R = pagemtimes(V, "none", U, "transpose");
    % Steps 5 and 6: the scale, CD, CRPIX and CRVAL.
    projVar = sum(projX(:, ok).^2 + projY(:, ok).^2, 1);
    fieldVar = sum(fieldRelX(:, ok).^2 + fieldRelY(:, ok).^2, 1);
    scaleDeg = rad2deg(sqrt(projVar./fieldVar));
    fitResults.cd(:, :, ok) = R.*reshape(scaleDeg, 1, 1, []);
    fitResults.scale(ok) = scaleDeg;
    fitResults.crpix(:, ok) = [fieldCenterX(ok); fieldCenterY(ok)];
    [crvalRa, crvalDec] = xyzToRadec([rx(ok); ry(ok); rz(ok)].');
    fitResults.crval(:, ok) = [crvalRa.'; crvalDec.'];

    % computeFieldCenterAndRadius: the field center and its min corner
    % through projectPixelToXyzTan.
    centerX = 0.5*(field.fieldMinX + field.fieldMaxX);
    centerY = 0.5*(field.fieldMinY + field.fieldMaxY);
    cdOk = fitResults.cd(:, :, ok);
    crpixOk = fitResults.crpix(:, ok);
    crvalOk = fitResults.crval(:, ok);
    [center, centerAtPole] = projectBatch(centerX, centerY, cdOk, crpixOk, crvalOk);
    cornerXyz = projectBatch(field.fieldMinX, field.fieldMinY, cdOk, crpixOk, crvalOk);
    radius = vecnorm(center - cornerXyz, 2, 1);
    fitResults.center(:, ok) = center;
    fitResults.radius(ok) = radius;
    fitResults.radiusDeg(ok) = rad2deg(acos(1.0 - radius.^2/2.0));
    okIds = find(ok);
    fallback(okIds(centerAtPole)) = true; % crval at a pole: the scalar branch
end
if any(fallback)
    fitResults = scalarFits(fitResults, starXYZ, fieldXY, field, find(fallback));
end
end

% =========================================================================
function means = wMean(X, starsPerQuad)
% wMean  Column means, added in BLAS's order.
%   means = wMean(X, starsPerQuad) is (w' * X)/D for w = ones(D, 1),
%   with the additions in the order BLAS does them.
if starsPerQuad == 4
    means = ((X(1, :) + X(2, :)) + (X(3, :) + X(4, :)))/4;
else
    means = (X(1, :) + (X(2, :) + X(3, :)))/3;
end
end

% =========================================================================
function [xyz, pole] = projectBatch(pixelX, pixelY, cdMatrix, crpix, crval)
% projectBatch  projectPixelToXyzTan for one pixel through many TAN WCSs.
%   [xyz, pole] = projectBatch(pixelX, pixelY, cdMatrix, crpix, crval)
%   projects the pixel through each WCS (TAN, not SIN). pole marks the
%   WCSs with CRVAL at a pole, which the caller redoes with the scalar
%   code.
U = pixelX - crpix(1, :);
V = pixelY - crpix(2, :);
iwcX = reshape(cdMatrix(1, 1, :), 1, []).*U + reshape(cdMatrix(1, 2, :), 1, []).*V;
iwcY = reshape(cdMatrix(2, 1, :), 1, []).*U + reshape(cdMatrix(2, 2, :), 1, []).*V;
x = -deg2rad(iwcX);
y = deg2rad(iwcY);
ra = deg2rad(crval(1, :));
dec = deg2rad(crval(2, :));
rx = cos(dec).*cos(ra);
ry = cos(dec).*sin(ra);
rz = sin(dec);
pole = rz >= 1.0 | rz <= -1.0;
ix = ry;
iy = -rx;
normI = hypot(ix, iy);
ix = ix./normI;
iy = iy./normI;
jx = iy.*rz;
jy = -ix.*rz;
jz = ix.*ry - iy.*rx;
normJ = sqrt(jx.^2 + jy.^2 + jz.^2);
jx = jx./normJ;
jy = jy./normJ;
jz = jz./normJ;
xyz = [ix.*x+jx.*y+rx; iy.*x+jy.*y+ry; jz.*y+rz];
xyz = xyz./vecnorm(xyz, 2, 1);
end

% =========================================================================
function fitResults = scalarFits(fitResults, starXYZ, fieldXY, field, fitIds)
% scalarFits  Fit the quads fitIds with the scalar functions.
for j = fitIds(:)'
    [wcs, scale] = fitTanWcs(starXYZ(:, :, j), fieldXY(:, :, j));
    [center, radius, radiusDeg] = computeFieldCenterAndRadius(wcs, field);
    fitResults.cd(:, :, j) = wcs.cd;
    fitResults.crpix(:, j) = wcs.crpix(:);
    fitResults.crval(:, j) = wcs.crval(:);
    fitResults.scale(j) = scale;
    fitResults.center(:, j) = center(:);
    fitResults.radius(j) = radius;
    fitResults.radiusDeg(j) = radiusDeg;
end
end

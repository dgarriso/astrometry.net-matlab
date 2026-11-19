function [nPeaks, starX, starY] = findObjectPeaks(skySubtracted, labelImage, noiseSigma, peakOpts)
% findObjectPeaks  Find the stars in every object.
%
%   [nPeaks, starX, starY] = findObjectPeaks(skySubtracted, labelImage,
%   noiseSigma, peakOpts) finds the peaks of each labeled object, in
%   label order, and gives each a sub-pixel position:
%     1. Skip objects smaller than 3 by 3 or larger than maxObjectSize
%        on a side.
%     2. Cut the object out of the background-subtracted image (other
%        pixels in its box set to 0) and smooth it with the PSF.
%     3. Find its peaks (findPeaksInObject), dropping those on the edge
%        of the cutout.
%     4. Refine each peak with refinePeak3x3 on the 3-by-3 box around it,
%        or, if that fails, on a 5-by-5 box sampled every other pixel; if
%        both fail, keep the peak's pixel.
%   It stops once maxPeaks peaks are found, so on a crowded image the
%   label order decides which stars are kept.
%
%   Input Arguments
%     skySubtracted - The background-subtracted image
%       numeric matrix
%     labelImage - The objects
%       double matrix the size of skySubtracted, from labelObjects
%     noiseSigma - Noise level
%       scalar, in image units; also the smallest peak value kept
%     peakOpts - The other settings
%       struct with fields psfSigma, minSeparation, saddleSigmas,
%       maxPerObject, maxPeaks, maxObjectSize and matchAstrometrySort
%
%   Output Arguments
%     nPeaks - Number of stars found
%       nonnegative integer scalar
%     starX, starY - Star positions
%       1-by-nPeaks double, in 1-based pixels of the image, holding
%       values rounded to single as the C code stores them
%
%   Algorithm
%     Sections 2.6 and 2.7 of PlateSolvingAlgorithm.md: deblending and
%     centroiding.
%
%   Porting Notes
%     Port of dallpeaks (util/dallpeaks.inc, util/dallpeaks.c), with
%     regionprops in place of its search for object bounds. As in
%     simplexy, the smallest peak value (minpeak) is the noise level.
%     max_gaussian, the C code's last-resort fit, never moves the peak
%     (see maxGaussian), so the peak's pixel is kept.
%
%   See also findPeaksInObject, refinePeak3x3, labelObjects, extractStars.

psfSigma = peakOpts.psfSigma;
minSeparation = peakOpts.minSeparation;
saddleSigmas = peakOpts.saddleSigmas;
maxPerObject = peakOpts.maxPerObject;
maxPeaks = peakOpts.maxPeaks;
maxObjectSize = peakOpts.maxObjectSize;
matchAstrometrySort = peakOpts.matchAstrometrySort;
minPeak = noiseSigma;

% Each object's bounding box, as dallpeaks finds them. labelImage numbers
% the objects from 0, with -1 for none; regionprops numbers them from 1,
% with 0 for none.
stats = regionprops(labelImage + 1, "BoundingBox");

% Skip objects smaller than 3x3 or larger than maxsize on a side, as
% dallpeaks does.
boxes = reshape([stats.BoundingBox], 4, [])';  % columns: [xmin-0.5 ymin-0.5 width height]
boxWidth = boxes(:, 3);
boxHeight = boxes(:, 4);
keep = (boxWidth >= 3) & (boxWidth <= maxObjectSize) & (boxHeight >= 3) & (boxHeight <= maxObjectSize);
keptLabels = find(keep);   % labels of the objects kept, from 1
boxes = boxes(keep, :);

% The peaks of each object, added to starX and starY as dallpeaks adds
% them to xcen and ycen.
nKept = numel(keptLabels);
starX = zeros(1, maxPeaks);
starY = zeros(1, maxPeaks);
nPeaks = 0;
for i = 1:nKept

    % dallpeaks' "if (*npeaks > maxnpeaks) break;": no more objects once
    % there are enough peaks.
    if (nPeaks > maxPeaks)
        break
    end

    % The object's cutout: its own pixels, and 0 elsewhere in its box
    % (dallpeaks' "make object cutout").
    label = keptLabels(i) - 1;    % labelImage's label, from 0
    xmin = boxes(i, 1) + 0.5;
    ymin = boxes(i, 2) + 0.5;
    boxW = boxes(i, 3);
    boxH = boxes(i, 4);
    xmax = xmin + boxW - 1;
    ymax = ymin + boxH - 1;
    objectImage = skySubtracted(ymin:ymax, xmin:xmax).*(labelImage(ymin:ymax, xmin:xmax) == label);

    % Smooth the cutout and find its peaks, as dallpeaks does:
    %   dsmooth2(oimage, onx, ony, dpsf, simage);
    %   dpeaks(simage, onx, ony, &nc, xc, yc, sigma, dlim, saddle,
    %          maxper, 0, 1, minpeak);
    % (findPeaksInObject has dpeaks' smoothimage 0 and checkpeaks 1
    % built in.)
    objectSmooth = gaussianSmooth(objectImage, psfSigma);
    [nFound, peakX, peakY] = findPeaksInObject(objectSmooth, noiseSigma, minSeparation, saddleSigmas, ...
        maxPerObject, minPeak, matchAstrometrySort);

    % Add the object's peaks to starX and starY (dallpeaks' "imore"
    % loop).
    nAdded = 0;
    for k = 1:nFound

        % dallpeaks' "Skipping subpeak: position out of bounds": a peak on
        % the cutout's edge has no 3x3 box ("xc[i] <= 0 || xc[i] >=
        % onx-1", 0-based, is "peakX(k) <= 1 || peakX(k) >= boxW" here).
        if (peakX(k) <= 1) || (peakX(k) >= boxW) || (peakY(k) <= 1) || (peakY(k) >= boxH)
            continue
        end

        % dallpeaks' "Skipping all further subpeaks: exceeded max number".
        if (nAdded + nPeaks >= maxPeaks)
            break
        end

        % Start from the peak's pixel, in the whole image's coordinates.
        fullX = peakX(k) + xmin - 1;
        fullY = peakY(k) + ymin - 1;
        centerX = fullX;
        centerY = fullY;

        % Refine it on the 3x3 box around the peak (dcen3x3).
        box3x3 = objectSmooth(peakY(k)-1:peakY(k)+1, peakX(k)-1:peakX(k)+1);
        [subX, subY] = refinePeak3x3(box3x3);
        if (subX ~= -1)
            centerX = (subX - 1) + fullX;
            centerY = (subY - 1) + fullY;
        elseif (peakX(k) >= 3) && (peakX(k) <= boxW - 2) && (peakY(k) >= 3) && (peakY(k) <= boxH - 2)
            % The 3x3 fit failed: try a 5x5 box sampled every other pixel,
            % as dallpeaks does.
            box5x5 = objectSmooth(peakY(k)-2:2:peakY(k)+2, peakX(k)-2:2:peakX(k)+2);
            [subX, subY] = refinePeak3x3(box5x5);
            if (subX ~= -1)
                centerX = 2*(subX - 1) + fullX;
                centerY = 2*(subY - 1) + fullY;
            else
                % Both failed: the C code's last resort, max_gaussian,
                % which never moves the peak (see maxGaussian).
                [gaussX, gaussY] = maxGaussian(objectSmooth, peakX(k), peakY(k), psfSigma);
                centerX = gaussX + xmin - 1;
                centerY = gaussY + ymin - 1;
            end
        end
        % (Too near the edge for the 5x5 box: dallpeaks keeps the peak's
        % pixel then too.)

        % dallpeaks stores the 0-based position in a float array; every
        % formula above is exact in double, so this is the only rounding.
        starX(nPeaks+nAdded+1) = double(single(centerX - 1)) + 1;
        starY(nPeaks+nAdded+1) = double(single(centerY - 1)) + 1;
        nAdded = nAdded + 1;
    end
    nPeaks = nPeaks + nAdded;

end

starX = starX(1:nPeaks);
starY = starY(1:nPeaks);

end

function [x, y] = maxGaussian(~, x0, y0, ~)
% maxGaussian  The C code's last-resort peak fit, which returns its input.
%   [x, y] = maxGaussian(image, x0, y0, sigma) returns x0 and y0.
%
%   Port of max_gaussian (util/dallpeaks.c), which is meant to refine a
%   peak by gradient ascent on a Gaussian fit. Its loop resets xdir and
%   ydir to 0 at the top of every pass and then breaks at once on
%   "xdir == 0 && ydir == 0", so it never moves the peak; its "BUGS"
%   comment says "Uses dead-reckon pixel center if dcen3x3 sux." The
%   port does the same, to match solve-field's output.

x = x0;
y = y0;

end

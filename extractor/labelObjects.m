function [labelImage, nObjects] = labelObjects(maskImage)
% labelObjects  Label the connected objects of a mask.
%
%   [labelImage, nObjects] = labelObjects(maskImage) gives each
%   connected group of marked pixels (8-connected) a label, numbered from
%   0 in row-major scan order, and every unmarked pixel -1:
%        mask image                 label image
%    . . . . . . . . .                  . . . . . . . . .
%    . . . 1 . . . . .                  . . . 0 . . . . .
%    . . 1 1 1 . . . .                  . . 0 0 0 . . . .
%    . . . 1 . . . . .     ------->     . . . 0 . . . . .
%    . . . . . . . . .                  . . . . . . . . .
%    . 1 1 . . . 1 . .                  . 1 1 . . . 2 . .
%    . 1 1 . . 1 1 1 .                  . 1 1 . . 2 2 2 .
%    . 1 1 . . . 1 . .                  . 1 1 . . . 2 . .
%    . . . . . . . . .                  . . . . . . . . .
%         (. = 0)                            (. = -1)
%
%   Input Arguments
%     maskImage - The mask
%       numeric or logical matrix, nonzero for marked pixels
%
%   Output Arguments
%     labelImage - The labels
%       double matrix the size of maskImage: 0 to nObjects-1, or -1
%     nObjects - Number of objects
%       nonnegative integer scalar
%
%   Algorithm
%     Section 2.5 of PlateSolvingAlgorithm.md, connected components.
%
%   Porting Notes
%     Takes the place of dfind2_u8 (util/dfind2.c, through util/dfind.c),
%     with bwconncomp and labelmatrix. The label order matters: the C
%     code scans row by row, and findObjectPeaks stops taking peaks once
%     the total reaches the 100000 limit, in label order, so a different
%     order keeps different stars on a crowded image. bwconncomp numbers
%     the objects column by column, so the mask is transposed before it
%     and the labels after.
%
%   See also makeDetectionMask, findObjectPeaks.

% Transposed in and out, so the labels follow row-major order (see the
% help).
labelImage = bwconncomp(maskImage');
labelImage = double(labelmatrix(labelImage))';
labelImage = labelImage - 1;    % dfind2's numbering: 0 up, -1 for none
nObjects = max(labelImage, [], "all") + 1;

end

function value = kthSmallest(array, k)
% kthSmallest  The k-th smallest element of an array.
%
%   value = kthSmallest(array, k) is the element that would be k-th in
%   ascending order. It uses mink, which finds the k smallest elements
%   without a full sort.
%
%   Input Arguments
%     array - The values
%       numeric array
%     k - Rank
%       positive integer scalar, at most numel(array)
%
%   Output Arguments
%     value - The k-th smallest value
%       scalar
%
%   Algorithm
%     Sections 2.2 and 2.3 of PlateSolvingAlgorithm.md: background and
%     noise estimation, which use it for medians and percentiles.
%
%   Porting Notes
%     Takes the place of dselip (util/dselip.c), which selects the k-th
%     element. Any method that returns the k-th order statistic gives
%     the same value.
%
%   See also estimateSkyBackground, estimateNoiseSigma.

smallest = mink(array, k);
value = smallest(k);

end

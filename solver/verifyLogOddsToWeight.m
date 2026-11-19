function weights = verifyLogOddsToWeight(logOdds)
% verifyLogOddsToWeight  Convert match log-odds to weights in [0, 1].
%
%   weights = verifyLogOddsToWeight(logOdds) is
%   exp(logOdds)/(1 + exp(logOdds)), with 1 for logOdds > 40 (where the
%   formula would give Inf/Inf) and 0 for logOdds < -700. A NaN gives a
%   NaN weight.
%
%   Input Arguments
%     logOdds - Log-odds of each match
%       numeric array, natural log
%
%   Output Arguments
%     weights - Weights
%       array the same size as logOdds
%
%   Algorithm
%     Section 6.5 of PlateSolvingAlgorithm.md, fitting the SIP terms,
%     where the weights are used.
%
%   Porting Notes
%     Port of verify_logodds_to_weight (solver/verify.c), vectorized.
%
%   See also refineSipWcs, writeCorrFile.

weights = zeros(size(logOdds));
isHigh = logOdds > 40;
isLow = logOdds < -700;
mid = ~isHigh & ~isLow;
weights(isHigh) = 1.0;
weights(isLow) = 0.0;
weights(mid) = exp(logOdds(mid))./(1.0 + exp(logOdds(mid)));
end

function [w, y_comb, QS] = Q_comb(q_forecast, y_out, tau, varargin)
%Q_comb Quantile forecast combination using inverse (cumulative) quantile scores.
%
%   [w, y_comb, QS] = Q_comb(q_forecast, y_out, tau)
%
%   Combines K sets of quantile forecasts using weights proportional to the
%   inverse of the (cumulative) quantile score, separately for each quantile.
%   Quantile scores are obtained via the CRPS decomposition in crps(...,method=2),
%   which returns the Gneiting & Ranjan (2011) quantile score for each tau.
%
%   INPUTS
%     q_forecast : F x Q x K array of quantile forecasts
%                 F = number of forecast origins (out-of-sample periods)
%                 Q = number of quantiles (must match numel(tau))
%                 K = number of models (or forecasters) to combine
%     y_out      : F x 1 vector of realizations (same F as q_forecast)
%     tau        : Q x 1 (or 1 x Q) vector of quantile levels in (0,1)
%
%   NAME-VALUE OPTIONS
%     'Window'       : 'expanding' (default) or 'rolling'
%     'RollingLength': positive integer, required if Window='rolling'
%     'Init'         : 'equal' (default) or 'inverse' for f=1 initial weights
%     'Eps'          : small positive number to stabilize divisions (default: 1e-12)
%
%   OUTPUTS
%     w      : Q x K x F array of weights (sum_k w(q,k,f)=1 for each q,f)
%     y_comb : F x Q matrix of combined quantile forecasts
%     QS     : Q x K x F array of quantile scores used to build weights
%
%   REFERENCES
%     - Gneiting, T. and Ranjan, R. (2011). Comparing density forecasts using
%       threshold- and quantile-weighted scoring rules. JBES.
%     - Gneiting, T. and Raftery, A.E. (2007). Strictly proper scoring rules,
%       prediction, and estimation. JASA.
%
%   NOTES
%     - This function expects crps.m and qs.m to be on the MATLAB path.
%     - q_forecast(f,:,k) must be a length-Q vector of forecasts at levels tau.
%
%   Example
%     tau = 0.1:0.1:0.9;
%     [w, ycomb] = Q_comb(q_forecast, y_out, tau);
%
%   (c) 2026 - cleaned/repackaged for publication
%   Original core logic: inverse score weighting by forecast origin.
%

% -------------------------
% Parse & validate inputs
% -------------------------
validateattributes(q_forecast, {'double','single'}, {'3d','nonempty','real'});
validateattributes(y_out, {'double','single'}, {'vector','nonempty','real'});
validateattributes(tau, {'double','single'}, {'vector','nonempty','real','>',0,'<',1});

[F, Q, K] = size(q_forecast);

y_out = y_out(:);
tau   = tau(:);

if numel(y_out) ~= F
    error('Q_comb:DimensionMismatch', 'y_out must have length F=size(q_forecast,1).');
end
if numel(tau) ~= Q
    error('Q_comb:DimensionMismatch', 'tau must have length Q=size(q_forecast,2).');
end

p = inputParser;
p.FunctionName = 'Q_comb';
addParameter(p, 'Window', 'expanding', @(s) any(strcmpi(s, {'expanding','rolling'})));
addParameter(p, 'RollingLength', [], @(x) isempty(x) || (isscalar(x) && x>=1 && mod(x,1)==0));
addParameter(p, 'Init', 'equal', @(s) any(strcmpi(s, {'equal','inverse'})));
addParameter(p, 'Eps', 1e-12, @(x) isscalar(x) && x>0);
parse(p, varargin{:});
opt = p.Results;

if strcmpi(opt.Window,'rolling') && isempty(opt.RollingLength)
    error('Q_comb:MissingOption', 'RollingLength must be provided when Window=''rolling''.');
end

% -------------------------
% Quantile scores
% -------------------------
QS = nan(Q, K, F, 'like', q_forecast);

for f = 1:F
    yf = y_out(f);
    for k = 1:K
        qfk = squeeze(q_forecast(f,:,k));
        % crps(...,2) returns a Qx1 vector of quantile scores at levels tau
        QS(:,k,f) = crps(qfk(:), yf, tau, 2);
    end
end

% Replace non-finite scores (can happen if inputs are degenerate)
QS(~isfinite(QS)) = NaN;

% -------------------------
% Build weights
% -------------------------
eps0 = opt.Eps;

invQS = 1 ./ max(QS, eps0);
invQS(~isfinite(invQS)) = 0;

w = zeros(Q, K, F, 'like', q_forecast);

for f = 1:F
    if f == 1
        switch lower(opt.Init)
            case 'equal'
                w(:,:,f) = 1 / K;
            case 'inverse'
                denom = sum(invQS(:,:,f), 2);
                denom = max(denom, eps0);
                w(:,:,f) = invQS(:,:,f) ./ denom;
        end
        continue
    end

    if strcmpi(opt.Window,'expanding')
        f0 = 1;
    else
        f0 = max(1, f - opt.RollingLength + 1);
    end

    cumInv = sum(invQS(:,:,f0:f), 3);     % Q x K
    denom  = sum(cumInv, 2);              % Q x 1
    denom  = max(denom, eps0);

    w(:,:,f) = cumInv ./ denom;
end

% -------------------------
% Combine forecasts
% -------------------------
% y_comb(f,q) = sum_k w(q,k,f) * q_forecast(f,q,k)
wFQK = permute(w, [3 1 2]);              % F x Q x K
y_comb = sum(q_forecast .* wFQK, 3);     % F x Q

end

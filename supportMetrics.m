function metrics = supportMetrics(cHat, cTrue, tol)
%SUPPORTMETRICS Compute support, coefficient, and false-selection metrics.
if nargin < 3
    tol = 1e-7;
end

cHat = cHat(:);
cTrue = cTrue(:);
if numel(cHat) ~= numel(cTrue)
    error('supportMetrics:SizeMismatch', ...
        'Estimated and true coefficient vectors must have equal length.');
end

truthScale = max(1, max(abs(cTrue)));
hatScale = max(1, max(abs(cHat)));
trueSupport = abs(cTrue) > tol * truthScale;
hatSupport = abs(cHat) > tol * hatScale;

tp = nnz(trueSupport & hatSupport);
fp = nnz(~trueSupport & hatSupport);
fn = nnz(trueSupport & ~hatSupport);

metrics.TPR = safeDivide(tp, tp + fn);
metrics.PPV = safeDivide(tp, tp + fp);
if metrics.TPR + metrics.PPV == 0
    metrics.F1 = 0;
else
    metrics.F1 = 2 * metrics.TPR * metrics.PPV / ...
        (metrics.TPR + metrics.PPV);
end
metrics.ExactSupport = double(isequal(trueSupport, hatSupport));
metrics.FalsePositives = fp;
metrics.FalseNegatives = fn;
metrics.CoefficientError = norm(cHat - cTrue) / max(norm(cTrue), eps);
metrics.EstimatedSparsity = nnz(hatSupport);
end

function value = safeDivide(numerator, denominator)
if denominator == 0
    if numerator == 0
        value = 1;
    else
        value = 0;
    end
else
    value = numerator / denominator;
end
end

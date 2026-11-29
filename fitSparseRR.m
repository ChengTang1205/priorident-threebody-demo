function fit = fitSparseRR(A, b, cfg)
%FITSPARSERR Subspace pursuit, contribution trimming, and RR selection.
b = b(:);
validRows = isfinite(b) & all(isfinite(A), 2);
A = A(validRows, :);
b = b(validRows);

columnNorm = vecnorm(A, 2, 1);
usable = columnNorm > 100 * eps(max(columnNorm));
if ~any(usable)
    error('fitSparseRR:EmptyDictionary', 'No usable dictionary columns.');
end

An = A(:, usable) ./ columnNorm(usable);
p = size(An, 2);
maxPath = min(p, cfg.maxSparsity + cfg.rrLookAhead);
path = repmat(struct('coefficient', [], 'support', [], 'residual', []), ...
    maxPath, 1);

for k = 1:maxPath
    cn = subspacePursuit(An, b, k);
    support = find(abs(cn) > 0);
    if isempty(support)
        [~, support] = max(abs(An' * b));
    end

    contribution = abs(cn(support)) .* vecnorm(An(:, support), 2, 1).';
    keep = contribution >= cfg.trimTau * max(contribution);
    support = support(keep);
    if isempty(support)
        [~, idx] = max(contribution);
        support = find(abs(cn) > 0);
        support = support(idx);
    end

    cn(:) = 0;
    cn(support) = lsqminnorm(An(:, support), b, 1e-10);
    path(k).coefficient = cn;
    path(k).support = support;
    path(k).residual = norm(An * cn - b)^2;
end

residuals = [path.residual];
L = min(cfg.rrLookAhead, maxPath - 1);
selected = max(1, maxPath - L);
if residuals(1) <= eps || L == 0
    selected = 1;
else
    for theta = 1:(maxPath - L)
        score = (residuals(theta) - residuals(theta + L)) / ...
            (L * residuals(1));
        if score < cfg.rrTolerance
            selected = theta;
            break
        end
    end
end

cn = path(selected).coefficient;
coefficient = zeros(size(A, 2), 1);
coefficient(usable) = cn ./ columnNorm(usable).';

fit.coefficient = coefficient;
fit.support = find(abs(coefficient) > 0);
fit.selectedSparsity = selected;
fit.residualPath = residuals;
fit.operatorResidual = norm(A * coefficient - b) / max(norm(b), eps);
fit.usableColumns = usable;
end

function x = subspacePursuit(A, b, k)
%SUBSPACEPURSUIT Standard SP with least-squares updates.
[~, p] = size(A);
k = min(k, p);
maxIterations = 20;

[~, order] = sort(abs(A' * b), 'descend');
support = sort(order(1:k));
xSupport = lsqminnorm(A(:, support), b, 1e-10);
residual = b - A(:, support) * xSupport;
bestResidual = norm(residual);

for iteration = 1:maxIterations
    [~, order] = sort(abs(A' * residual), 'descend');
    merged = union(support, order(1:k));
    mergedCoefficient = lsqminnorm(A(:, merged), b, 1e-10);
    [~, magnitudeOrder] = sort(abs(mergedCoefficient), 'descend');
    candidate = sort(merged(magnitudeOrder(1:k)));
    candidateCoefficient = lsqminnorm(A(:, candidate), b, 1e-10);
    candidateResidual = b - A(:, candidate) * candidateCoefficient;
    candidateNorm = norm(candidateResidual);

    if isequal(candidate, support) || ...
            candidateNorm >= bestResidual * (1 - 1e-12)
        break
    end
    support = candidate;
    residual = candidateResidual;
    bestResidual = candidateNorm;
end

x = zeros(p, 1);
x(support) = lsqminnorm(A(:, support), b, 1e-10);
end

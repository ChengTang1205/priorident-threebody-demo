function [cases, tests] = fit_three_body_cases(z, time, cfg)
%FIT_THREE_BODY_CASES Fit the four methods to one shared noisy trajectory.
dt = time(2)-time(1);
[scalar, mapped] = three_body_dictionary(z);
baseStrong = compress(scalar(3:end-2,:), ...
    (-z(5:end,:)+8*z(4:end-1,:)-8*z(2:end-3,:)+z(1:end-4,:))/(12*dt));
jointStrong = cell(18,1);
jointWeak = cell(18,1);
strongCols = 1:58;
strongFits = cell(1,18);
weakFits = cell(1,18);
tests = zeros(18, 2);

for j = 1:18
    strongTarget = (-z(5:end,j)+8*z(4:end-1,j)-8*z(2:end-3,j)+z(1:end-4,j))/(12*dt);
    jointStrong{j} = compress(mapped{j}(3:end-2,:), strongTarget);

    % Same adaptive temporal test functions for both weak configurations.
    [halfWidth, degree] = three_body_test_window(z(:,j), time);
    tests(j,:) = [halfWidth, degree];
    kernels = temporalKernels(halfWidth, degree, dt);
    kernels = kernels / sum(kernels(1,:));
    assert(all(isfinite(kernels), 'all') && all(kernels(1,[1 end]) == 0), ...
        'ThreeBody:InvalidTest', 'Temporal test must vanish at its support ends.');
    % Discretization of (3.1): -int(z phi') = int(Theta(z) phi).
    rhs = -conv(z(:,j), flip(kernels(2,:).'), 'valid') * dt;
    phi = flip(kernels(1,:).');
    weakA = conv2(scalar, phi, 'valid') * dt;
    mappedActive = any(mapped{j}, 1);
    weakHam = zeros(numel(rhs), 58);
    if any(mappedActive)
        weakHam(:,mappedActive) = conv2(mapped{j}(:,mappedActive), phi, 'valid') * dt;
    end
    weakReduced = compress(weakA, rhs);
    jointWeak{j} = compress(weakHam, rhs);
    strongFits{j} = solve(baseStrong(:,strongCols), baseStrong(:,58+j), cfg);
    weakFits{j} = solve(weakReduced(:,strongCols), weakReduced(:,59), cfg);
end

cases(1) = pack([strongFits{:}]);
cases(2) = pack([weakFits{:}]);
S = vertcat(jointStrong{:});
W = vertcat(jointWeak{:});
cases(3) = pack(solve(S(:,strongCols), S(:,59), cfg));
cases(4) = pack(solve(W(:,strongCols), W(:,59), cfg));
end

function reduced = compress(A, b)
% Economy QR of [A,b] preserves the residual norm for every coefficient
% vector, including on restricted supports. Exact zero columns stay zero.
active = any(A, 1);
[~, R] = qr([A(:,active), b], 0);
reduced = zeros(size(R,1), size(A,2)+size(b,2));
reduced(:,[active, true(1,size(b,2))]) = R;
end

function fit = solve(A, b, cfg)
% SP -> contribution trimming -> least squares -> RR -> restricted LS.
% Scale only the target to make the RR roundoff check relative to its norm.
scale = norm(b);
assert(isfinite(scale) && scale > 0 && all(isfinite(A), 'all'), ...
    'ThreeBody:InvalidRegression', 'Cannot fit a zero or nonfinite regression.');
fit = fitSparseRR(A, b / scale, cfg);
selected = fit.support;
fit.coefficient(:) = 0;
if ~isempty(selected)
    n = vecnorm(A(:,selected), 2, 1);
    fit.coefficient(selected) = ...
        lsqminnorm(A(:,selected)./n, b/scale, 1e-10) .* (scale./n.');
end
fit.support = find(fit.coefficient ~= 0);
fit.residualPath = fit.residualPath * scale^2;
fit.targetNorm = scale;
fit.operatorResidual = norm(A*fit.coefficient-b) / scale;
end

function result = pack(fits)
target = [fits.targetNorm];
absoluteResidual = [fits.operatorResidual] .* target;
result = struct('coefficient', [fits.coefficient], 'models', fits, ...
    'fitResidual', norm(absoluteResidual) / norm(target));
end

function K = temporalKernels(m, p, dt)
% phi(t) = a(t)^p b(t)^p on [-m*dt,m*dt], where a+b=1.
% da/dt = -db/dt = 1/(2*m*dt); differentiate by the product rule.
x = linspace(-1, 1, 2*m+1);
a = (1+x)/2;
b = (1-x)/2;
ap = a.^p;
bp = b.^p;
d = ((p*a.^(p-1)).*bp - ap.*(p*b.^(p-1))) * (1/(2*(m*dt)));
K = [ap.*bp; d];
end

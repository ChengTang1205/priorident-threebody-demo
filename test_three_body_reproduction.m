function test_three_body_reproduction()
%TEST_THREE_BODY_REPRODUCTION Verify the mapped basis and RR corner cases.
previousRng = rng();
cleanup = onCleanup(@() rng(previousRng));
cfg = three_body_config();
problem = buildPaperThreeBodyProblem();
z = problem.cleanState([1 87 701],:);
[S, H, spec] = three_body_dictionary(z);
assert(isequal(size(S), [3 58]) && numel(H) == 18);
assert(numel(unique(spec.featureNames)) == 58 && numel(spec.stateNames) == 18);

% All 58 analytic Hamiltonian columns, including the non-physical
% candidate potentials, must match their numerical gradient.
for j = 1:18
    direction = j+9;
    sign = 1;
    if j > 9, direction = j-9; sign = -1; end
    dz = zeros(1,18);
    dz(direction) = 1e-6;
    finiteDifference = sign * ...
        (three_body_dictionary(z+dz)-three_body_dictionary(z-dz)) / (2e-6);
    assert(norm(H{j}-finiteDifference,'fro') < 5e-8, ...
        'ThreeBody:GradientTest', 'Incorrect J*grad(phi) in component %d.', j);
end

% R1=0, first threshold crossing after retaining two terms, and a trimmed
% term below tau. These check the reused solver without giving it truth.
A = eye(6);
fit = fitSparseRR(A, [3;0;0;0;0;0], cfg);
assert(fit.selectedSparsity == 1 && isequal(fit.support, 1));
fit = fitSparseRR(A, [3;1;0;0;0;0], cfg);
assert(fit.selectedSparsity == 2 && isequal(fit.support, [1;2]));
fit = fitSparseRR(A, [3;.2;0;0;0;0], cfg);
assert(fit.selectedSparsity == 1 && isequal(fit.support, 1));
cfg.rrTolerance = 0; % exercise no strict crossing with a flat path
fit = fitSparseRR(A, [3;.2;0;0;0;0], cfg);
assert(fit.selectedSparsity == 3 && isequal(fit.support, 1));

% Smoke-test the adaptive window on clean and noisy series.
for delta = [0 .01 .10 .50]
    noisy = problem.noiseBuilder(problem.cleanState, delta, 460805);
    for j = [1 3 6 11 12 16]
        [m, p] = three_body_test_window(noisy(:,j), problem.time);
        assert(m >= 1 && 2*m+1 <= numel(problem.time) && p >= 3);
        assert(m == round(m) && p == round(p));
    end
end
fprintf('THREEBODY_UNIT_TESTS=PASS\n');
end

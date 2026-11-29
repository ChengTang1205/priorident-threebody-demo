function problem = buildPaperThreeBodyProblem()
%BUILDPAPERTHREEBODYPROBLEM Generate the original perturbed figure-eight.
[clean, time, meta] = generateTrajectory();
problem = struct('time', time, 'dt', meta.dt, 'cleanState', clean, ...
    'trueRhs', @threeBodyRhs, 'noiseBuilder', @componentwiseNsrNoise, ...
    'meta', meta);
end

function [state, time, meta] = generateTrajectory()
dt = 0.01;
time = (0:dt:100).';
q = [-0.97000436, 0.24308753, 0, 0, 0, 0, ...
    0.97000436, -0.24308753, 0];
p = [0.466203685, 0.432365730, 0.001, ...
    -0.932407370, -0.864731460, 0, ...
    0.466203685, 0.432365730, -0.001];
state = zeros(numel(time), 18);
state(1, :) = [q, p];
for index = 1:numel(time)-1
    value = state(index, :);
    k1 = threeBodyRhs(value);
    k2 = threeBodyRhs(value + 0.5 * dt * k1);
    k3 = threeBodyRhs(value + 0.5 * dt * k2);
    k4 = threeBodyRhs(value + dt * k3);
    state(index + 1, :) = value + dt * (k1 + 2*k2 + 2*k3 + k4) / 6;
end
meta = struct('dt', dt, 'finalTime', time(end), ...
    'initialPosition', q, 'initialMomentum', p, ...
    'gravity', 1, 'masses', ones(1, 3));
end

function value = threeBodyRhs(state)
q = reshape(state(1, 1:9), 3, 3).';
p = reshape(state(1, 10:18), 3, 3).';
acceleration = zeros(3);
pairs = [1 2; 1 3; 2 3];
for pairIndex = 1:3
    i = pairs(pairIndex, 1);
    j = pairs(pairIndex, 2);
    delta = q(i, :) - q(j, :);
    force = -delta / norm(delta)^3;
    acceleration(i, :) = acceleration(i, :) + force;
    acceleration(j, :) = acceleration(j, :) - force;
end
value = [reshape(p.', 1, 9), reshape(acceleration.', 1, 9)];
end

function noisy = componentwiseNsrNoise(clean, delta, seed)
rng(seed, 'twister');
noisy = clean;
if delta == 0
    return
end
for component = 1:size(clean, 2)
    centered = clean(:, component) - mean(clean(:, component));
    scale = sqrt(mean(centered.^2));
    noisy(:, component) = clean(:, component) + ...
        delta * scale * randn(size(clean, 1), 1);
end
end

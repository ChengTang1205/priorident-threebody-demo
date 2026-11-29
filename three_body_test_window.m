function [halfWidth, degree] = three_body_test_window(series, time)
%THREE_BODY_TEST_WINDOW Historical adaptive spectral corner, in linear time.
% Reference for the spectral cutoff principle: Messenger and Bortz,
% Weak SINDy for Partial Differential Equations, J. Comput. Phys. (2021).
% We compute the split objective with prefix and suffix moments.
N = numel(time);
y = cumsum(abs(fftshift(fft(series(:)))));
y = y(1:ceil(N/2));
M = numel(y);
assert(all(y > 0 & isfinite(y)), 'ThreeBody:InvalidSpectrum', ...
    'Expected positive, finite cumulative amplitudes for this trajectory.');
y = y/y(end);                           % relative errors are scale invariant
x = (0:M-1).'/(M-1);                     % uniform frequency axis, rescaled
k = (4:M-3).';
w = 1./y;
s = [w.^2, x.*w.^2, (x.*w).^2, w, x.*w, ones(M,1)];
prefix = cumsum(s, 1);
suffix = flipud(cumsum(flipud(s), 1));
m1 = (y(k)-y(1)) ./ x(k);
m2 = (y(end)-y(k)) ./ (1-x(k));
[e1, scale1] = loss(prefix(k,:), y(1)*ones(size(k)), m1);
[e2, scale2] = loss(suffix(k,:), y(end)-m2, m2);
fast = e1+e2;
% Directly evaluate candidates that could tie after rounding of the moments.
uncertainty = (scale1+scale2)*(64*M*eps);
[~, best] = min(fast);
candidates = find(fast-uncertainty <= fast(best)+uncertainty(best));
assert(~isempty(candidates));
direct = zeros(size(candidates));
for i = 1:numel(candidates)
    j = candidates(i);
    split = k(j);
    L = y(1) + m1(j)*x(1:split);
    R = y(end) + m2(j)*(x(split:end)-1);
    direct(i) = norm((L-y(1:split))./y(1:split))^2 + ...
        norm((R-y(split:end))./y(split:end))^2;
end
[~, best] = min(direct);
corner = M-k(candidates(best));

% Convert the spectral cutoff to a half-width and test-function degree.
tau = 1e-10;
tauhat = 2;
f = @(m) log((2*m-1)./m.^2) .* ...
    (4*pi^2*corner^2*m.^2-3*N^2*tauhat^2)-2*N^2*tauhat^2*log(tau);
m = fzero(f, [1 2/sqrt(tau)]);
if m > N/2-1
    m = N/2/corner;
end
halfWidth = min(floor((N-1)/2), ceil(m));
degree = max(3, floor(log(tau)/log(1-(1-1/halfWidth)^2)));
end

function [value, scale] = loss(s, b, m)
% Sum ((b + m*x)/y - 1)^2 from sufficient statistics on each segment.
terms = [b.^2, 2*b.*m, m.^2, -2*b, -2*m, ones(size(m))] .* s;
value = sum(terms,2);
scale = sum(abs(terms),2);
end

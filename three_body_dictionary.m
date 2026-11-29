function [scalar, mapped, spec] = three_body_dictionary(z)
%THREE_BODY_DICTIONARY Eq. (4.2) and the analytic map J*grad(phi), Eq. (4.4).
% States: [q1 q2 q3 p1 p2 p3], each vector ordered x, y, z.
q = z(:, 1:9);
p = z(:, 10:18);
n = size(z, 1);
scalar = zeros(n, 58);
scalar(:, 1) = 1;
wantMap = nargout >= 2;
wantSpec = nargout >= 3;
if wantMap
    % One matrix per state equation; each column shares its coefficient
    % with the same column in all other components.
    mapped = repmat({zeros(n, 58)}, 1, 18);
end
if wantSpec
    names = strings(1, 58);
    names(1) = "1";
    truthBase = zeros(58, 18);
    truthPrior = zeros(58, 1);
    components = ["x", "y", "z"];
end
for k = 1:9
    col = 2 + 5*(k-1);
    scalar(:, col:col+4) = [p(:,k), q(:,k), q(:,k).*p(:,k), p(:,k).^2, q(:,k).^2];
    if wantMap
        mapped{k}(:, [col, col+2, col+3]) = [ones(n,1), q(:,k), 2*p(:,k)];
        mapped{9+k}(:, [col+1, col+2, col+4]) = [-ones(n,1), -p(:,k), -2*q(:,k)];
    end
    if wantSpec
        tag = sprintf('%d%s', ceil(k/3), components(mod(k-1,3)+1));
        qName = "q" + tag;
        pName = "p" + tag;
        names(col:col+4) = [pName, qName, qName+"*"+pName, pName+"^2", qName+"^2"];
        truthBase(col, k) = 1;
        truthPrior(col+3) = 0.5;
    end
end
pairs = [1 2; 1 3; 2 3];
for k = 1:3
    ii = 3*pairs(k,1)-2:3*pairs(k,1);
    jj = 3*pairs(k,2)-2:3*pairs(k,2);
    d = q(:,ii)-q(:,jj);
    r = vecnorm(d, 2, 2);
    assert(all(r > 0 & isfinite(r)), 'ThreeBody:Collision', ...
        'An observed pair has zero or nonfinite separation.');
    potential = 46+k;
    forceCols = 49+3*(k-1)+(1:3);
    force = d ./ r.^3;
    scalar(:,potential) = -1 ./ r;
    scalar(:,forceCols) = force;
    if wantMap
        for a = 1:3
            % d/dq_i,a of the three components of (q_i-q_j)/r^3.
            grad = -3*d(:,a).*d ./ r.^5;
            grad(:,a) = grad(:,a) + 1./r.^3;
            values = [force(:,a), grad];
            mapped{9+ii(a)}(:, [potential, forceCols]) = -values;
            mapped{9+jj(a)}(:, [potential, forceCols]) = values;
        end
    end
    if wantSpec
        tag = sprintf('%d%d', pairs(k,1), pairs(k,2));
        names(potential) = "-1/r" + tag;
        names(forceCols) = "q" + tag + components + "/r" + tag + "^3";
        truthPrior(potential) = 1;
        for a = 1:3
            truthBase(forceCols(a),9+ii(a)) = -1;
            truthBase(forceCols(a),9+jj(a)) = 1;
        end
    end
end
if wantSpec
    spec = struct('featureNames', names, 'stateNames', ...
        [compose("q%d",repelem(1:3,3))+repmat(components,1,3), ...
         compose("p%d",repelem(1:3,3))+repmat(components,1,3)], ...
        'truthBase', truthBase, 'truthPrior', truthPrior);
end
end

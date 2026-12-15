function [beta, info] = gradient_descent(model, t, y, beta0, tol, maxit)
%GRADIENT_DESCENT  Scaled gradient descent for nonlinear least squares.
%   [BETA, INFO] = GRADIENT_DESCENT(MODEL, T, Y, BETA0, TOL, MAXIT) moves
%   along the scaled steepest-descent direction
%       d = D^(-2) * J' * (y - f),   D = diag(||J(:,i)||),
%   which is the direction that Levenberg-Marquardt takes for large lambda.
%   The step length ALPHA starts at 1, is halved until the sum of squares
%   decreases, and is doubled after each accepted step.
%   Stops when ||alpha*d|| <= TOL*(1+||beta||).
%   INFO fields as in GAUSS_NEWTON.
beta = beta0(:);  alpha = 1;
[f, J] = model(beta, t);  res = y(:) - f;  sse = res' * res;  nfev = 1;
info.hist = beta;  info.converged = false;
for k = 1:maxit
    d = (J' * res) ./ sum(J.^2, 1)';
    while true
        bnew = beta + alpha * d;
        rnew = y(:) - model(bnew, t);  snew = rnew' * rnew;  nfev = nfev + 1;
        if (isfinite(snew) && snew < sse) || alpha < 1e-16, break; end
        alpha = alpha / 2;
    end
    if alpha < 1e-16, break; end
    step = norm(alpha * d);
    beta = bnew;  sse = snew;  alpha = 2 * alpha;
    [f, J] = model(beta, t);  res = y(:) - f;  nfev = nfev + 1;
    info.hist(:, end+1) = beta;
    if step <= tol * (1 + norm(beta)), info.converged = true; break; end
end
info.iter = k;  info.sse = sse;  info.nfev = nfev;
end

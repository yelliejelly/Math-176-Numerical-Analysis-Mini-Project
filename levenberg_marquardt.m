function [beta, info] = levenberg_marquardt(model, t, y, beta0, tol, maxit)
%LEVENBERG_MARQUARDT  Levenberg-Marquardt method for nonlinear least squares.
%   [BETA, INFO] = LEVENBERG_MARQUARDT(MODEL, T, Y, BETA0, TOL, MAXIT)
%   minimizes ||y - f(beta)||^2. Each step solves the damped problem
%       min ||J*delta - res||^2 + lambda*||D*delta||^2,  D = diag(||J(:,i)||),
%   written as one stacked least squares problem and solved by QR.
%   A step is accepted only if it lowers the sum of squares; then lambda
%   is divided by 10, otherwise it is multiplied by 10 and the step is
%   tried again (Marquardt's rule). lambda -> 0 gives Gauss-Newton;
%   large lambda gives a short scaled gradient-descent step.
%   It also stops (converged) when no damped step can lower the SSE any
%   more, i.e. BETA is a minimum to machine precision.
%   INFO fields as in GAUSS_NEWTON, plus INFO.lambda (history).
beta = beta0(:);  lambda = 1e-3;
[f, J] = model(beta, t);  res = y(:) - f;  sse = res' * res;
info.hist = beta;  info.lambda = lambda;  info.converged = false;
nfev = 1;
for k = 1:maxit
    D = diag(sqrt(sum(J.^2, 1)));
    while true
        delta = [J; sqrt(lambda) * D] \ [res; zeros(numel(beta), 1)];
        bnew = beta + delta;
        fnew = model(bnew, t);  nfev = nfev + 1;  rnew = y(:) - fnew;  snew = rnew' * rnew;
        if isfinite(snew) && snew < sse, break; end
        lambda = 10 * lambda;
        if lambda > 1e16, break; end
    end
    if lambda > 1e16                    % no step lowers the SSE: beta is a
        info.converged = true;  break;  % minimum to machine precision
    end
    beta = bnew;  sse = snew;  lambda = max(lambda / 10, 1e-12);
    [f, J] = model(beta, t);  nfev = nfev + 1;  res = y(:) - f;
    info.hist(:, end+1) = beta;  info.lambda(end+1) = lambda;
    if norm(delta) <= tol * (1 + norm(beta))
        info.converged = true;  break;
    end
end
info.iter = k;  info.sse = sse;  info.nfev = nfev;
end

function [beta, info] = damped_gauss_newton(model, t, y, beta0, tol, maxit)
%DAMPED_GAUSS_NEWTON  Gauss-Newton method with step halving (line search).
%   [BETA, INFO] = DAMPED_GAUSS_NEWTON(MODEL, T, Y, BETA0, TOL, MAXIT)
%   computes the same step DELTA as GAUSS_NEWTON, but moves only a fraction
%   ALPHA of it. ALPHA starts at 1 and is halved (at most 50 times) until
%   the sum of squares decreases. Only the length of the step changes, not
%   its direction. Stops when ||delta|| <= TOL*(1+||beta||), or when no
%   fraction of the step lowers the sum of squares.
%   Stopping does not mean that BETA is the global minimum: the driver
%   checks that separately. INFO fields as in GAUSS_NEWTON.
beta = beta0(:);
[f, J] = model(beta, t);  res = y(:) - f;  sse = res' * res;  nfev = 1;
info.hist = beta;  info.converged = false;
for k = 1:maxit
    if any(~isfinite(J(:))), break; end
    delta = J \ res;
    alpha = 1;  accepted = false;
    for h = 0:50
        bnew = beta + alpha * delta;
        rnew = y(:) - model(bnew, t);  snew = rnew' * rnew;  nfev = nfev + 1;
        if isfinite(snew) && snew < sse, accepted = true; break; end
        alpha = alpha / 2;
    end
    small = norm(delta) <= tol * (1 + norm(beta));
    if accepted
        beta = bnew;  sse = snew;
        [f, J] = model(beta, t);  res = y(:) - f;  nfev = nfev + 1;
        info.hist(:, end+1) = beta;
    end
    if small, info.converged = true; break; end
    if ~accepted                        % no fraction of the step lowers the SSE;
        info.converged = true;  break;  % same stopping rule as in LM
    end
end
info.iter = k;  info.sse = sse;  info.nfev = nfev;
end

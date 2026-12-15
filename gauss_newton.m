function [beta, info] = gauss_newton(model, t, y, beta0, tol, maxit)
%GAUSS_NEWTON  Plain Gauss-Newton method for nonlinear least squares.
%   [BETA, INFO] = GAUSS_NEWTON(MODEL, T, Y, BETA0, TOL, MAXIT) minimizes
%   ||y - f(beta)||^2, where [f, J] = MODEL(beta, t). Each step solves the
%   linear least squares problem J*delta = y - f by QR (backslash), with
%   no line search, as in class. Stops when ||delta|| <= TOL*(1+||beta||).
%   INFO.iter      number of iterations
%   INFO.converged true if the step test was met before MAXIT
%   INFO.hist      iterates, one column per iteration (column 1 = BETA0)
%   INFO.sse       final sum of squared residuals
%   INFO.nfev      number of times MODEL was called
beta = beta0(:);
info.hist = beta;  info.converged = false;
for k = 1:maxit
    [f, J] = model(beta, t);
    delta = J \ (y(:) - f);
    beta = beta + delta;
    info.hist(:, end+1) = beta;
    if any(~isfinite(beta)), break; end
    if norm(delta) <= tol * (1 + norm(beta))
        info.converged = true;  break;
    end
end
info.iter = k;  info.nfev = k + 1;
f = model(beta, t);
info.sse = sum((y(:) - f).^2);
end

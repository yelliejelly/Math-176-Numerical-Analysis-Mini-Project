function [P, J] = logistic_model(beta, t)
%LOGISTIC_MODEL  Logistic growth curve and its Jacobian.
%   [P, J] = LOGISTIC_MODEL(BETA, T) evaluates
%       P(t) = K / (1 + exp(-r (t - t0))),   BETA = [K; r; t0],
%   at the column vector T, and returns the Jacobian J (numel(T)-by-3)
%   with columns dP/dK, dP/dr, dP/dt0.
K = beta(1);  r = beta(2);  t0 = beta(3);
t = t(:);
E = exp(-r * (t - t0));
D = 1 + E;
P = K ./ D;
if nargout > 1
    J = [1 ./ D, K * E .* (t - t0) ./ D.^2, -K * r * E ./ D.^2];
end
end

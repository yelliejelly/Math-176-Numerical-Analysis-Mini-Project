function q = quartiles(v)
%QUARTILES  First quartile, median and third quartile of the vector V.
%   Uses the nearest sorted values, so no toolbox is needed.
v = sort(v(:));  n = numel(v);
q = [v(max(1, round(0.25 * n))); median(v); v(max(1, round(0.75 * n)))];
end

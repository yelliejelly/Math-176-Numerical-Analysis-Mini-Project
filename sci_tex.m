function s = sci_tex(x)
%SCI_TEX  Format X as LaTeX scientific notation, e.g. 2.3\times10^{4}.
e = floor(log10(abs(x)));
s = sprintf('\\ensuremath{%.1f\\times10^{%d}}', x / 10^e, e);
end

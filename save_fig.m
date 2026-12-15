function save_fig(f, name)
%SAVE_FIG  Save figure F as figures/NAME.png and figures/NAME.pdf.
%   The plots are first made slightly smaller, so that the titles and the
%   axis labels are not cut off at the edges of the saved image.
ax = findobj(f, 'Type', 'axes');
for k = 1:numel(ax)
    if strcmp(get(ax(k), 'Tag'), 'colorbar') || strcmp(get(ax(k), 'Tag'), 'legend')
        continue                         % Octave stores these as axes too
    end
    p = get(ax(k), 'Position');
    set(ax(k), 'Position', [p(1), 0.19, p(3) - 0.04, 0.68]);
end
set(f, 'PaperPositionMode', 'auto');
print(f, fullfile('figures', [name '.png']), '-dpng', '-r200');
print(f, fullfile('figures', [name '.pdf']), '-dpdf');
end

function texdef(fid, name, fmt, val)
%TEXDEF  Write \newcommand{\NAME}{VALUE} so the report quotes live numbers.
fprintf(fid, '\\newcommand{\\%s}{%s}\n', name, sprintf(fmt, val));
end

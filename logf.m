function logf(fid, varargin)
%LOGF  Print to the screen and to an open results file.
fprintf(varargin{:});
fprintf(fid, varargin{:});
end

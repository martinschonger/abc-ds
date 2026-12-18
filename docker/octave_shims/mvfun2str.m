function [str_repr, str_arr] = mvfun2str(mvfun, varargin)
% Octave shim for upstream mvfun2str.m, which needs MATLAB's Symbolic Math Toolbox (sym/vpa).
% Returns the anonymous-function text instead of the expanded polynomial; the demo driver prints
% the fitted polynomials itself with YALMIP's sdisplay.
str_arr = {func2str(mvfun)};
str_repr = sprintf('[%s]\n', strrep(str_arr{1}, '%', '%%'));
end

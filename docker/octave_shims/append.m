function out = append(varargin)
% Octave shim for MATLAB's append(): concatenates text; returns a cell if any input is a cell.
% Used by fvb.m to build 'penbmi.<option>' names.
is_cell = any(cellfun(@iscell, varargin));
parts = cellfun(@(a) local_char(a), varargin, 'UniformOutput', false);
out = [parts{:}];
if is_cell
    out = {out};
end
end

function c = local_char(a)
if iscell(a)
    c = char(a{1});
else
    c = char(a);
end
end

function out = replace(str, old, new)
% Octave shim for MATLAB's replace() on char/cellstr (YALMIP keeps its own sdpvar/lmi methods).
if iscell(str)
    out = cellfun(@(s) strrep(s, char(old), char(new)), str, 'UniformOutput', false);
else
    out = strrep(char(str), char(old), char(new));
end
end

function tf = ismembc(a, s)
% Octave shim for MATLAB's internal ismembc (membership in a sorted set), used by YALMIP's
% sedumi2pen when building the PENBMI/PENLAB problem.
tf = ismember(a, s);
end

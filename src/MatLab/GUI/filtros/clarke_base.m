function [ea, eb, mu] = clarke_base()
%CLARKE_BASE  Base ortonormal de Clarke invariante en potencia (ea x eb = mu),
%   la misma que usan notch_cuaternion y rls_cuaternion.
mu = [1 1 1]/sqrt(3);
ea = [2 -1 -1]/sqrt(6);
eb = [0 1 -1]/sqrt(2);
end

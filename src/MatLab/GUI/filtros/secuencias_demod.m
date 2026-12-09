function [Sp, Sm, X0] = secuencias_demod(x60, fs, f0, ciclos)
%SECUENCIAS_DEMOD  Secuencias positiva y negativa de una componente de f0 por
%   demodulación compleja del vector de Clarke con promedio causal de un
%   número entero de ciclos (anula exactamente el término en 2 f0).
%
%   [Sp, Sm, X0] = secuencias_demod(x60, fs, f0, ciclos)
%   Sp, Sm : vector de Clarke complejo (misma convención que rls_cuaternion)
%   X0     : amplitud compleja de la secuencia cero sobre el eje mu
if nargin < 4, ciclos = 3; end
[ea, eb, mu] = clarke_base();
N  = size(x60,1); n = (0:N-1).';
w0 = 2*pi*f0/fs;
L  = round(ciclos*fs/f0);
z  = x60*ea.' + 1i*(x60*eb.');
e  = exp(1i*w0*n);
h  = ones(L,1)/L;
Sp = filter(h, 1, z.*conj(e)) .* e;
Sm = filter(h, 1, z.*e) .* conj(e);
X0 = 2*filter(h, 1, (x60*mu.').*conj(e));
end

function [C, nb] = census1d(s, r)
%CENSUS1D  Transformada Census causal de una señal 1D.
%
%   [C, nb] = census1d(s, r)
%
%   Para cada n, el centro es s(n-r) y se compara con sus 2r vecinos
%   s(n-2r), ..., s(n) (sin el centro):  bit_k = s(vecino_k) > s(centro).
%   C(n) es el código entero en [0, 2^(2r) - 1] (retardo de r muestras).
%   Es invariante a cualquier transformación monótona creciente de s
%   (ganancia, offset, compresión), por lo que no depende de la escala de
%   corriente ni de la calibración del sensor.
%
%   nb = 2r bits por código.  Las primeras 2r muestras quedan en 0.
s = s(:); N = numel(s); nb = 2*r;
C = zeros(N, 1);
centro = s((2*r+1:N) - r);
b = 0;
for k = 0:2*r
    if k == r, continue; end
    vec = s((2*r+1:N) - 2*r + k);
    C(2*r+1:N) = C(2*r+1:N) + (vec > centro) * 2^b;
    b = b + 1;
end
end

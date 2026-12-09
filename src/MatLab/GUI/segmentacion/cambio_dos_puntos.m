function [u, v, J] = cambio_dos_puntos(a, mseg)
%CAMBIO_DOS_PUNTOS  Segmento [u, v-1] que minimiza la suma de cuadrados del
%   modelo sano -> falla -> sano (mismo nivel antes y después), por búsqueda
%   exhaustiva O(M^2) con sumas acumuladas. a: M x F. v = M+1 permite que la
%   falla siga hasta el final; u = 1 que ya estuviera al inicio.
M = size(a,1); F = size(a,2);
S1 = [zeros(1,F); cumsum(a)]; S2 = [zeros(1,F); cumsum(a.^2)];
J = inf; u = 1; v = M + 1;
for uu = 1:M-mseg+1
    vv = ((uu+mseg):(M+1)).';
    si1 = S1(vv,:) - S1(uu,:);  si2 = S2(vv,:) - S2(uu,:);  ni = vv - uu;
    so1 = S1(M+1,:) - si1;      so2 = S2(M+1,:) - si2;      no = M - ni;
    c = sum(si2 - si1.^2./ni, 2) + sum(so2 - so1.^2./max(no,1), 2);
    c(no == 0) = inf;
    [m, k] = min(c);
    if m < J, J = m; u = uu; v = vv(k); end
end
end

function [Z, nombres, signo] = rasgos_energia(x, fs, metodo, varargin)
%RASGOS_ENERGIA  Rasgos de energía para segmentar, con cualquier filtro de entrada.
%
%   [Z, nombres, signo] = rasgos_energia(x, fs, metodo, 'BW', 10, 'fasecero', true)
%
%   metodo: cualquiera de filtrar_fundamental ('rls_q', 'notch2_ff', 'butter', ...)
%   Z = [log(E-/E+), log E+, log Er], con E+ = |S+|^2, E- = |S-|^2 y
%   Er = <|x - x60|^2> (promedio exponencial, constante 'Te' = 0.05 s).
%   Los filtros sin secuencias nativas obtienen S+ y S- por demodulación
%   (secuencias_demod, 3 ciclos). Sirve para aislar el efecto del filtro de
%   entrada en la segmentación: el resto de la cadena es idéntico.
%
%   'fasecero' true: promedio de la pasada directa y la inversa (con las fases
%   B y C intercambiadas, porque invertir el tiempo intercambia S+ y S-).

p.bw = 10; p.fasecero = true; p.te = 0.05;
for i = 1:2:numel(varargin), p.(lower(varargin{i})) = varargin{i+1}; end
nombres = {'log_Em_Ep','log_Ep','log_Er'};
signo = [+1 +1 +1];
Z = una_pasada(x, fs, metodo, p);
if p.fasecero
    Z2 = una_pasada(flipud(x(:,[1 3 2])), fs, metodo, p);
    Z = (Z + flipud(Z2))/2;
end
end

function Z = una_pasada(x, fs, metodo, p)
[x60, S] = filtrar_fundamental(metodo, x, fs, 'BW', p.bw);
lam = 1 - 1/(p.te*fs);
Er = filter(1 - lam, [1 -lam], sum((x - x60).^2, 2));
lg = @(v) log(max(v, 1e-12));
Ep = abs(S.Sp).^2; Em = abs(S.Sm).^2;
Z = [lg(Em ./ max(Ep, eps)), lg(Ep), lg(Er)];
end

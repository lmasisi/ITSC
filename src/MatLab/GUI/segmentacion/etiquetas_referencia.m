function [ref, env] = etiquetas_referencia(x, fs, varargin)
%ETIQUETAS_REFERENCIA  Referencia offline (no causal) del segmento con falla.
%
%   [ref, env] = etiquetas_referencia(x, fs)
%
%   No usa ninguno de los filtros ni rasgos que se comparan después: sólo la
%   amplitud de cada fase en una ventana centrada de 3 ciclos exactos
%   (50 muestras a 1 kHz / 60 Hz), normalizada por su mediana. El modelo es
%   sano -> falla -> sano con el mismo nivel antes y después:
%
%       a(n) = mu_out + (mu_in - mu_out) * 1[n1 <= n < n2] + ruido
%
%   y (n1, n2) se obtiene por búsqueda exhaustiva (mínimos cuadrados) sobre
%   log(a) diezmada (invariante a la escala de cada fase) y luego se refina
%   muestra a muestra.
%
%   ref.ini, ref.fin : inicio y fin de la falla [s]  (NaN si no hay falla)
%   ref.n1, ref.n2   : índices (base 1)
%   ref.salto        : cambio relativo de amplitud por fase (mu_in/mu_out - 1)
%   ref.hay_falla    : max|salto| > 'umbral'
%   ref.cens_ini/fin : true si el segmento toca el borde útil (la falla ya
%                      estaba presente al inicio / seguía al final)
%   env              : envolvente normalizada por el nivel sano, N x 3
%
%   Opciones: 'f0' (60), 'ciclos' (3), 't_ini' y 't_fin' (0.15 s: descartan
%   el ahusamiento de ~70 ms de la adquisición en ambos extremos),
%   'umbral' (0.03), 'dec' (5), 'min_seg' (0.1 s)

p.f0 = 60; p.ciclos = 3; p.t_ini = 0.15; p.t_fin = 0.15; p.umbral = 0.03;
p.dec = 5; p.min_seg = 0.1;
for k = 1:2:numel(varargin), p.(lower(varargin{k})) = varargin{k+1}; end

N = size(x,1);
L = round(p.ciclos*fs/p.f0);
x = x - mean(x);
env = sqrt(2*movmean(x.^2, L));                 % amplitud por fase (ventana centrada)
n0 = round(p.t_ini*fs) + 1;
nf = N - round(p.t_fin*fs);
lenv = log(max(env, eps));

% búsqueda gruesa sobre la señal diezmada
id = (n0:p.dec:nf).';
a  = lenv(id,:);
M  = numel(id);
mseg = max(2, round(p.min_seg*fs/p.dec));
[i1, i2, J] = busca2(a, mseg);
% refinamiento a resolución completa en una vecindad de +-2*dec
a  = lenv(n0:nf,:);
r1 = max(1, (i1-1)*p.dec+1 - 2*p.dec) : min(size(a,1), (i1-1)*p.dec+1 + 2*p.dec);
r2 = max(1, (i2-1)*p.dec+1 - 2*p.dec) : min(size(a,1)+1, (i2-1)*p.dec+1 + 2*p.dec);
best = inf;
S1 = [zeros(1,3); cumsum(a)]; S2 = [zeros(1,3); cumsum(a.^2)]; T = size(a,1);
for u = r1
    for v = r2
        if v - u < mseg*p.dec, continue; end
        c = costo(S1, S2, T, u, v);
        if c < best, best = c; b1 = u; b2 = v; end
    end
end
n1 = b1 + n0 - 1; n2 = b2 + n0 - 1;
mi = mean(lenv(n1:n2-1,:)); mo = mean(lenv([n0:n1-1, n2:nf],:));
% El corto entre espiras aumenta la corriente: el segmento con falla es el de
% mayor amplitud total. Si el segmento hallado está por debajo del exterior y
% toca un borde, la falla es su complemento (ya estaba presente al inicio o
% seguía al final de la adquisición).
if sum(mi - mo) < 0
    if n2 > nf - 2*p.dec           % segmento [n1, fin]: la falla es [n0, n1)
        n2 = n1; n1 = n0;
    elseif n1 < n0 + 2*p.dec       % segmento [inicio, n2): la falla es [n2, fin]
        n1 = n2; n2 = nf + 1;
    end
    mi = mean(lenv(n1:n2-1,:)); mo = mean(lenv([n0:n1-1, n2:nf],:));
end
ref.salto = exp(mi - mo) - 1;
ref.hay_falla = max(abs(ref.salto)) > p.umbral;
env = env ./ exp(mo);                           % 1 = nivel sano
ref.cens_ini = ref.hay_falla && (n1 - n0) < 2*p.dec;
ref.cens_fin = ref.hay_falla && (nf - n2) < 2*p.dec;
ref.n_util = [n0 nf];
if ref.hay_falla
    ref.n1 = n1; ref.n2 = n2; ref.ini = (n1-1)/fs; ref.fin = (n2-1)/fs;
else
    ref.n1 = NaN; ref.n2 = NaN; ref.ini = NaN; ref.fin = NaN;
end
ref.J = J; ref.p = p;
end

% ----------------------------------------------------------------------
function [i1, i2, J] = busca2(a, mseg)
% (i1, i2) que minimizan la suma de cuadrados del modelo sano-falla-sano
M = size(a,1);
S1 = [zeros(1,3); cumsum(a)]; S2 = [zeros(1,3); cumsum(a.^2)];
J = inf; i1 = 1; i2 = M;
for u = 1:M-mseg+1
    v = (u+mseg):(M+1);                 % v = M+1: la falla sigue hasta el final
    c = costo(S1, S2, M, u, v);
    [m, k] = min(c);
    if m < J, J = m; i1 = u; i2 = v(k); end
end
end

function c = costo(S1, S2, T, u, v)
% segmento interior [u, v-1], exterior el resto; v puede ser vector
v = v(:);
si1 = S1(v,:) - S1(u,:);  si2 = S2(v,:) - S2(u,:);  ni = v - u;
so1 = S1(T+1,:) - si1;    so2 = S2(T+1,:) - si2;    no = T - ni;
c = sum(si2 - si1.^2./ni, 2) + sum(so2 - so1.^2./max(no,1), 2);
c(no == 0) = inf;                       % el modelo exige algo de nivel sano
end

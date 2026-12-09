function seg = segmentar_falla(Z, signo, fs, metodo, varargin)
%SEGMENTAR_FALLA  Localiza el segmento con falla en una adquisición completa.
%
%   seg = segmentar_falla(Z, signo, fs, metodo, ...)
%
%   Z     : N x F rasgos (rasgos_segmentacion), signo: 1 x F (+1 crece con la falla)
%   metodo:
%     'cambio2'  fuera de línea: dos puntos de cambio (sano-falla-sano) por
%                mínimos cuadrados exhaustivos sobre los rasgos estandarizados
%     'hmm'      fuera de línea: HMM gaussiano de 2 estados (Baum-Welch + Viterbi)
%     'cusum'    en línea: CUSUM de Page sobre el índice compuesto, con línea
%                base estimada en los primeros 't_base' s útiles
%     'picos'    fuera de línea: Z son rasgos de TRANSICIÓN (p. ej. distancia
%                de Hamming Census, entropía de permutación, log Er, curtosis),
%                que tienen picos en la entrada y salida de la falla. Se toman
%                los dos picos más altos separados al menos 'min_seg'; el lado
%                con falla lo decide el rasgo de nivel 'nivel' (N x 1, crece
%                con la falla, p. ej. log(E-/E+)).
%
%   seg.ini, seg.fin [s], seg.hay (lógico), seg.score (tamaño de efecto),
%   seg.s (índice compuesto por muestra, diezmado), seg.t
%
%   Refinamiento: 'trans' (N x 1, rasgo de transición) y 'ventana' (0.06 s):
%   cada borde detectado se mueve al máximo de 'trans' en +-ventana, sólo si
%   ese máximo supera 'prominencia' (12) desviaciones robustas del ruido del
%   rasgo (estimado lejos de los bordes).
%   CUSUM: 'deriva' (10) y 'h' (30) en desviaciones de la línea base (la
%   ondulación sana llega a ~6 sigma; la falla más débil del dataset, ~35 sigma).
%
%   Opciones: 't_ini', 't_fin' (0.15 s de borde), 'dec' (5), 'umbral' (2.0,
%   tamaño de efecto mínimo para declarar falla), 'min_seg' (0.1 s),
%   't_base' (0.4 s), 'h' (umbral CUSUM en desviaciones, 30), 'deriva' (10),
%   'estandarizar' ('robusta' | 'clasica' | 'ninguna'), 'direccion' (true:
%   regla física "la falla es el lado de mayor índice"; false para ablación)

p.t_ini = 0.15; p.t_fin = 0.15; p.dec = 5; p.umbral = 2.0; p.min_seg = 0.1;
p.t_base = 0.4; p.h = 30; p.deriva = 10; p.nivel = []; p.rel2 = 0.25;
p.trans = []; p.ventana = 0.06; p.prominencia = 12;
p.estandarizar = 'robusta'; p.direccion = true;
for i = 1:2:numel(varargin), p.(lower(varargin{i})) = varargin{i+1}; end

N  = size(Z,1);
n0 = round(p.t_ini*fs) + 1; nf = N - round(p.t_fin*fs);
id = (n0:p.dec:nf).';
Zd = Z(id,:) .* signo(:).';
% estandarización por registro (no usa etiquetas)
switch lower(p.estandarizar)
    case 'robusta'                       % mediana / MAD, recortada a +-50
        med = median(Zd, 1); mad = 1.4826*median(abs(Zd - med), 1);
        Zs = (Zd - med) ./ max(mad, 1e-9);
        Zs = max(min(Zs, 50), -50);
    case 'clasica'                       % media / desviación estándar
        Zs = (Zd - mean(Zd, 1)) ./ max(std(Zd, 0, 1), 1e-9);
    case 'ninguna'
        Zs = Zd;
end
M = size(Zs,1);
mseg = max(2, round(p.min_seg*fs/p.dec));
seg.t = (id-1)/fs; seg.metodo = metodo;

switch lower(metodo)
    case 'cambio2'
        [u, v] = cambio_dos_puntos(Zs, mseg);
        lab = false(M,1); lab(u:v-1) = true;
    case 'hmm'
        s = mean(Zs, 2);
        lab = hmm2(s);
        lab = mayor_tramo(lab);
        if ~any(lab), lab(1) = true; end
    case 'cusum'
        % Totalmente causal: la estandarización usa sólo la línea base inicial
        % (no la mediana/MAD de todo el registro) y una mediana móvil causal
        % quita los valles de log(E-/E+) cuando S- pasa por cero en la transición.
        s  = mean((Zd - median(Zd(1:max(5,round(p.t_base*fs/p.dec)),:),1)) ./ ...
                  max(1.4826*median(abs(Zd(1:max(5,round(p.t_base*fs/p.dec)),:) - ...
                  median(Zd(1:max(5,round(p.t_base*fs/p.dec)),:),1)),1), 1e-9), 2);
        s  = movmedian(s, [8 0]);
        nb = max(5, round(p.t_base*fs/p.dec));
        mb = mean(s(1:nb)); sb = std(s(1:nb)) + 1e-9;
        sz = (s - mb)/sb;
        g = 0; on = NaN; off = NaN; z0 = nb;
        for i = nb+1:M                         % Page: subida
            g = max(0, g + sz(i) - p.deriva);
            if g == 0, z0 = i; end
            if g > p.h, on = i; break; end
        end
        lab = false(M,1); lab(1) = true;
        if ~isnan(on)
            on0 = z0 + 1;                      % último cero del acumulador
            w  = on:min(M, on + nb);
            fl = median(sz(w)); sf = max(1, 1.4826*median(abs(sz(w) - fl)));
            g = 0; z1 = on;
            for i = on+1:M                     % Page: bajada respecto a fl/2
                u = (sz(i) - fl/2)/sf;
                g = max(0, g - u - p.deriva);
                if g == 0, z1 = i; end
                if g > p.h, off = i; break; end
            end
            if isnan(off), off0 = M + 1; else, off0 = z1 + 1; end
            lab = false(M,1); lab(on0:off0-1) = true;
        end
        Zs = sz;                               % el efecto se mide en la escala causal
    case 'picos'
        st = mean(Zs, 2);
        st = movmean(st, 5);
        [~, k1] = max(st);
        st2 = st; st2(max(1,k1-mseg):min(M,k1+mseg)) = -inf;
        [h2, k2] = max(st2);
        lv = p.nivel(id); lv = (lv - median(lv))/(1.4826*median(abs(lv - median(lv))) + 1e-9);
        if h2 > p.rel2*st(k1)                 % dos transiciones
            a = min(k1,k2); b = max(k1,k2);
            lab = false(M,1); lab(a:b-1) = true;
        else                                  % una sola transición: la falla toca un borde
            lab = false(M,1); lab(1:k1-1) = true;
            if mean(lv(1:k1-1)) < mean(lv(k1:end)), lab = ~lab; end
        end
        Zs = lv;                              % el tamaño de efecto se mide en el rasgo de nivel
    otherwise
        error('método desconocido');
end

% ---- dirección (la falla es el lado con mayor índice compuesto) ----
s = mean(Zs, 2);
if p.direccion && ~strcmpi(metodo, 'cusum') && any(~lab) && mean(s(lab)) < mean(s(~lab))
    i1 = find(lab, 1); i2 = find(lab, 1, 'last') + 1;
    if i2 > M - 2, lab(:) = false; lab(1:i1-1) = true;
    elseif i1 < 3, lab(:) = false; lab(i2:end) = true;
    end
end
% ---- tamaño de efecto del índice compuesto ----
if all(lab) || ~any(lab)
    d = 0;
else
    d = (mean(s(lab)) - mean(s(~lab))) / sqrt((var(s(lab)) + var(s(~lab)))/2 + 1e-12);
end
seg.score = d;
seg.hay = d > p.umbral;
i1 = find(lab, 1); i2 = find(lab, 1, 'last');
seg.ini = seg.t(i1); seg.fin = seg.t(i2) + p.dec/fs;
if ~seg.hay, seg.ini = NaN; seg.fin = NaN; end
% ---- refinamiento opcional de bordes con un rasgo de transición ----
% (máximo de 'trans' en +-'ventana' s alrededor de cada borde no censurado)
if ~isempty(p.trans) && seg.hay
    tr = p.trans(:); w = round(p.ventana*fs);
    b = [seg.ini seg.fin];
    % nivel de ruido del rasgo de transición: todo el registro útil salvo
    % +-0.2 s alrededor de cada borde detectado
    lejos = false(N,1); lejos(n0:nf) = true;
    for j = 1:2
        nbj = round(b(j)*fs) + 1;
        lejos(max(1,nbj-200):min(N,nbj+200)) = false;
    end
    md = median(tr(lejos)); sd = 1.4826*median(abs(tr(lejos) - md)) + 1e-12;
    for j = 1:2
        nbj = round(b(j)*fs) + 1;
        if nbj <= n0 + p.dec || nbj >= nf - p.dec, continue; end   % borde censurado
        r = max(n0, nbj - w):min(nf, nbj + w);
        [pk, kk] = max(tr(r));
        % sólo se acepta un pico prominente respecto al ruido del rasgo; si
        % no, se conserva el borde del detector de nivel
        if (pk - md)/sd > p.prominencia
            b(j) = (r(kk) - 1)/fs;
        end
    end
    seg.ini = b(1); seg.fin = b(2);
end
seg.s = s; seg.lab = lab;
end

% ======================================================================
function lab = hmm2(s)
% HMM gaussiano de 2 estados sobre la serie s (Baum-Welch con escalamiento)
M = numel(s);
q = quantile(s, [0.25 0.85]);
mu = q(:); sg = [std(s); std(s)]/2 + 1e-6;
A = [0.995 0.005; 0.005 0.995]; pi0 = [0.5; 0.5];
for it = 1:30
    B = [normpdf(s, mu(1), sg(1)), normpdf(s, mu(2), sg(2))].' + 1e-300;
    al = zeros(2,M); be = ones(2,M); c = zeros(1,M);
    al(:,1) = pi0.*B(:,1); c(1) = sum(al(:,1)); al(:,1) = al(:,1)/c(1);
    for t = 2:M
        al(:,t) = (A.'*al(:,t-1)).*B(:,t); c(t) = sum(al(:,t)); al(:,t) = al(:,t)/c(t);
    end
    for t = M-1:-1:1
        be(:,t) = A*(B(:,t+1).*be(:,t+1)) / c(t+1);
    end
    ga = al.*be; ga = ga./sum(ga,1);
    xi = zeros(2);
    for t = 1:M-1
        xi = xi + (al(:,t)*(B(:,t+1).*be(:,t+1)).').*A / c(t+1);
    end
    A = xi./sum(xi,2); A = max(A, 1e-6); A = A./sum(A,2);
    mu = (ga*s)./sum(ga,2);
    sg = sqrt(sum(ga.*(s.' - mu).^2, 2)./sum(ga,2)) + 1e-6;
    pi0 = ga(:,1);
end
% Viterbi
B = log([normpdf(s, mu(1), sg(1)), normpdf(s, mu(2), sg(2))].' + 1e-300);
lA = log(A); dl = log(pi0 + 1e-300) + B(:,1); bp = zeros(2,M);
for t = 2:M
    [m1, i1] = max(dl + lA(:,1)); [m2, i2] = max(dl + lA(:,2));
    dl = [m1; m2] + B(:,t); bp(:,t) = [i1; i2];
end
[~, st] = max(dl); path = zeros(M,1); path(M) = st;
for t = M:-1:2, path(t-1) = bp(path(t), t); end
[~, kf] = max(mu);                      % estado de falla = media mayor
lab = path == kf;
end

function lab = mayor_tramo(lab)
% conserva el tramo contiguo más largo (un solo segmento con falla)
d = diff([false; lab(:); false]);
s = find(d == 1); e = find(d == -1) - 1;
if isempty(s), return; end
[~, k] = max(e - s);
lab(:) = false; lab(s(k):e(k)) = true;
end

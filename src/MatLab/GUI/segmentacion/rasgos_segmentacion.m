function [Z, nombres, signo, aux] = rasgos_segmentacion(x, fs, varargin)
%RASGOS_SEGMENTACION  Rasgos por muestra para segmentar la falla ITSC.
%
%   [Z, nombres, signo, aux] = rasgos_segmentacion(x, fs, 'BW', 10, ...)
%
%   Z      : N x F, un rasgo por columna (causales salvo el retardo de la ventana)
%   nombres: nombres de los rasgos
%   signo  : +1 si el rasgo crece con la falla, -1 si decrece (fijado a priori
%            por la física, no aprendido de los datos)
%   aux    : salidas intermedias (q60, |q|, energia_entropia, ...)
%
%   Grupos:
%     energía     : log(E-/E+), log E+, log Er, log Edc
%     entropía    : Hs (Shannon), H2 (Rényi), Hpol (polarización), elipticidad
%     estadísticos: rizo = std/media de |q| (ventana de 6 periodos de 120 Hz),
%                   curtosis de |q|
%     no paramétricos (sobre |q|, módulo del cuaternión de la fundamental):
%                   census_H   entropía del histograma de códigos Census
%                   census_per distancia de Hamming entre C(n) y C(n-25)
%                              (25 muestras = 3 periodos exactos de 120 Hz)
%                   perm_H     entropía de permutación (Bandt-Pompe)
%
%   Opciones: 'BW' ancho de banda del RLS [Hz] (10), 'f0' (60), 'Te' constante
%   de los promedios de energía [s] (0.05), 'W' ventana de estadísticos [muestras]
%   (50), 'Wc' ventana Census / permutación (100), 'r' radio Census (2),
%   'crudo' true -> los rasgos de |q| se calculan sin filtrar (para comparar)

p.bw = 10; p.f0 = 60; p.te = 0.05; p.w = 50; p.wc = 100; p.r = 2; p.crudo = true;
p.algebra = 'cuaternion'; p.fasecero = false;
for i = 1:2:numel(varargin), p.(lower(varargin{i})) = varargin{i+1}; end
N = size(x,1);

if p.fasecero
    % Versión fuera de línea sin retardo: promedio de la pasada directa y la
    % inversa. Invertir el tiempo invierte el sentido de giro (S+ <-> S-), por
    % eso en la pasada inversa se intercambian las fases B y C.
    a = varargin; i = find(strcmpi(a(1:2:end), 'fasecero'))*2 - 1; a(i:i+1) = [];
    [Z1, nombres, signo, aux] = rasgos_segmentacion(x, fs, a{:});
    Z2 = rasgos_segmentacion(flipud(x(:,[1 3 2])), fs, a{:});
    Z = (Z1 + flipud(Z2))/2;
    aux.Z_directo = Z1;
    return
end

% ---- energía y entropía (RLS cuaterniónico o bicomplejo, modelo general) ----
F = energia_entropia(x, fs, 'algebra', p.algebra, 'f0', p.f0, 'Q', p.f0/p.bw, 'Te', p.te);
lg = @(v) log(max(v, 1e-12));

% ---- módulo del cuaternión (fundamental filtrada) ----
m = sqrt(sum(F.q60.^2, 2));
W = p.w;
mu_m = movmean(m, [W-1 0]);
sd_m = movstd(m, [W-1 0]);
rizo = sd_m ./ max(mu_m, eps);
c = m - mu_m;
k4 = movmean(c.^4, [W-1 0]) ./ max(movmean(c.^2, [W-1 0]).^2, eps);

% ---- Census sobre |q| ----
% Por defecto sobre |q| crudo (sólo sin DC): sano -> |q| constante + ruido,
% códigos aleatorios; falla -> rizo determinista de 120 Hz, códigos periódicos.
if p.crudo
    xs = x - movmean(x, [round(fs/p.f0)-1 0]);
    mc = sqrt(sum(xs.^2, 2));
else
    mc = m;
end
[C, nb] = census1d(mc, p.r);
nc = 2^nb;
H = zeros(N,1);
cnt = zeros(nc,1);
Wc = p.wc;
lag = round(3*fs/(2*p.f0));                         % 3 periodos de 120 Hz = 25 muestras
dif = bitxor(C, [zeros(lag,1); C(1:end-lag)]);
pc = sum(dec2bin(dif, nb) == '1', 2) / nb;          % Hamming normalizada
for n = 1:N
    cnt(C(n)+1) = cnt(C(n)+1) + 1;
    if n > Wc, cnt(C(n-Wc)+1) = cnt(C(n-Wc)+1) - 1; end
    q = cnt(cnt > 0) / min(n, Wc);
    H(n) = -sum(q.*log(q)) / log(nc);
end
ham = movmean(pc, [Wc-1 0]);

% ---- entropía de permutación (orden 4, retardo 2) sobre |q| ----
ord = 4; tau = 2;
idx = (1:N).' - tau*(ord-1:-1:0);
pat = zeros(N,1);
valid = idx(:,1) >= 1;
[~, rk] = sort(mc(max(idx(valid,:),1)), 2);
pat(valid) = rk * (ord.^(0:ord-1)).';
[~, ~, pid] = unique(pat);
np = max(pid); cntp = zeros(np,1); Hpe = zeros(N,1);
for n = 1:N
    cntp(pid(n)) = cntp(pid(n)) + 1;
    if n > Wc, cntp(pid(n-Wc)) = cntp(pid(n-Wc)) - 1; end
    q = cntp(cntp > 0) / min(n, Wc);
    Hpe(n) = -sum(q.*log(q)) / log(factorial(ord));
end

L3 = round(3*fs/(2*p.f0));                       % 3 periodos de 120 Hz: quita el rizo
Z = [lg(F.Em_rel), lg(F.Ep), lg(F.Er), lg(F.Edc), ...
     F.Hs, F.H2, movmean(F.Hpol, [L3-1 0]), movmean(F.elip, [L3-1 0]), ...
     rizo, k4, ...
     H, ham, Hpe];
nombres = {'log_Em_Ep','log_Ep','log_Er','log_Edc', ...
           'Hs','H2','Hpol','elip', ...
           'rizo_q','curt_q', ...
           'census_H','census_per','perm_H'};
signo = [+1 +1 +1 +1, +1 +1 -1 +1, +1 -1, -1 -1 -1];
aux.F = F; aux.m = m; aux.mc = mc; aux.C = C; aux.p = p;
end

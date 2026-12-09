function [x, V] = sintetica_itsc(fs, varargin)
%SINTETICA_ITSC  Señal trifásica sintética calibrada con RAW_Signals_SF_25C.
%
%   [x, V] = sintetica_itsc(fs, 'SNR', 30, ...)
%
%   Parámetros medidos en los registros sanos (HLT): corriente pico ~2.85 A,
%   f0 = 60.00 +- 0.03 Hz, |V2|/|V1| sano 1.6-4 %, armónicos < 0.05 %,
%   ahusamiento de ~70 ms en ambos extremos de la adquisición, y modulación de
%   amplitud lenta (~2.5 Hz) en el segmento con falla.
%
%   Opciones (por defecto entre paréntesis):
%     'N' (5000)  'SNR' (30 dB, respecto a la fundamental; Inf = sin ruido)
%     'f0' (60 + U(-0.03, 0.03))   'V1' (2.85)   'desb_sano' (U(0.016, 0.04))
%     't_on' (U(1.4, 1.8))  'dur' (U(2.2, 2.6))
%     'k1' factor de V1 en la falla (U(1.05, 1.35))
%     'desb_falla' |V2|/|V1| en la falla (U(0.08, 0.30))
%     'am' modulación de amplitud en la falla (0.015 a 2.5 Hz)
%     'arm' amplitudes relativas de [3 5 7] armónicos ([0 5e-4 3e-4])
%     'taper' (true)  'V0' secuencia cero relativa (0.005)
%
%   x : N x 3 medida;  V : verdad, con
%     V.x60 (N x 3), V.Sp, V.Sm (Clarke complejo), V.desb = |Sm|/|Sp|,
%     V.t_on, V.t_off, V.falla (N x 1 lógico), V.f0

p.n = 5000; p.snr = 30; p.f0 = 60 + 0.06*(rand - 0.5); p.v1 = 2.85;
p.desb_sano = 0.016 + 0.024*rand; p.t_on = 1.4 + 0.4*rand; p.dur = 2.2 + 0.4*rand;
p.k1 = 1.05 + 0.30*rand; p.desb_falla = 0.08 + 0.22*rand; p.am = [0.015 2.5];
p.arm = [0 5e-4 3e-4]; p.taper = true; p.v0 = 0.005;
for i = 1:2:numel(varargin), p.(lower(varargin{i})) = varargin{i+1}; end

N = p.n; n = (0:N-1).'; t = n/fs; w = 2*pi*p.f0/fs;
falla = t >= p.t_on & t < p.t_on + p.dur;
f1 = 2*pi*rand; f2 = 2*pi*rand; f2f = 2*pi*rand; f0p = 2*pi*rand;
% fasores de Fortescue (amplitud pico por fase)
V1 = p.v1*exp(1i*f1)*ones(N,1);
V1(falla) = V1(falla)*p.k1 .* (1 + p.am(1)*sin(2*pi*p.am(2)*t(falla)));
V2 = p.desb_sano*p.v1*exp(1i*f2)*ones(N,1);
V2(falla) = p.desb_falla*abs(V1(falla)).*exp(1i*f2f);
V0 = p.v0*p.v1*exp(1i*f0p)*ones(N,1);
a = exp(1i*2*pi/3);
E = exp(1i*w*n);
x60 = real([E.*(V0+V1+V2), E.*(V0+a^2*V1+a*V2), E.*(V0+a*V1+a^2*V2)]);
x = x60;
for h = 1:numel(p.arm)
    if p.arm(h) == 0, continue; end
    m = 2*h + 1; Eh = exp(1i*m*w*n + 1i*2*pi*rand);
    x = x + p.arm(h)*p.v1*real([Eh, Eh*a^(2*m), Eh*a^m]);
end
if isfinite(p.snr)
    Ps = mean(x60(:).^2);
    x = x + sqrt(Ps/10^(p.snr/10))*randn(N,3);
end
if p.taper                                          % ahusamiento de la adquisición
    L = 70; wv = ones(N,1);
    r = 0.5*(1 - cos(pi*(0:L-1).'/L)); wv(1:L) = r; wv(end-L+1:end) = flipud(r);
    x = x .* wv;
end
[ea, eb] = clarke_base();
% Clarke invariante en potencia: z = sqrt(3/2) (V1 e^{jwn} + conj(V2) e^{-jwn})
V.Sp = sqrt(3/2)*V1.*E;
V.Sm = sqrt(3/2)*conj(V2).*conj(E);
V.x60 = x60; V.desb = abs(V2)./abs(V1);
V.t_on = p.t_on; V.t_off = p.t_on + p.dur; V.falla = falla; V.f0 = p.f0; V.p = p;
V.ea = ea; V.eb = eb;
end

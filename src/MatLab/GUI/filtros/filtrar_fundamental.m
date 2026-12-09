function [x60, S] = filtrar_fundamental(metodo, x, fs, varargin)
%FILTRAR_FUNDAMENTAL  Interfaz común para extraer la componente de f0 de una
%   señal trifásica con los filtros propuestos y los del estado del arte.
%
%   [x60, S] = filtrar_fundamental(metodo, x, fs, 'BW', 5, 'f0', 60, ...)
%
%   x    : N x 3 [A B C]
%   x60  : N x 3, componente fundamental (todas las secuencias)
%   S    : estructura con
%          .Sp, .Sm  secuencias positiva/negativa (vector de Clarke complejo,
%                    invariante en potencia; |Sp|^2 = 1.5|V1|^2)
%          .nativo   true si el método estima las secuencias por sí mismo;
%                    si no, se calculan con SECUENCIAS_DEMOD sobre x60
%          .causal   true si el método es causal (implementable en línea)
%          .nombre   etiqueta para tablas
%
%   'BW' es el ancho de banda nominal a -3 dB [Hz] (el mismo para todos los
%   métodos que lo admiten, para compararlos en igualdad de condiciones).
%
%   Métodos propuestos (álgebra hipercompleja):
%     'notch2_ff'   notch real de 2o orden, x - filtfilt(notch)   (caso 1, fase cero)
%     'notch2'      notch real de 2o orden causal                  (caso 1)
%     'bicomplejo'  separador bicomplejo de 1er orden desacoplado   (caso 3)
%     'rls_q'       RLS cuaterniónico, modelo general, con DC
%     'rls_bc'      RLS bicomplejo, modelo secuencias (canales e+, e-), con DC
%   Estado del arte:
%     'butter'      Butterworth pasa-banda orden 2 (x2 por filtfilt), fase cero
%     'fir'         FIR pasa-banda (ventana Kaiser), fase lineal compensada
%     'sogi'        SOGI-QSG por fase (Rodríguez/Ciobotaru 2006), k = BW/f0
%     'dsogi'       DSOGI-PNSC sobre alfa-beta (Rodríguez et al. 2006)
%     'kalman'      Kalman de fasor rotatorio (Girgis 1984), ganancia estacionaria
%     'sdft'        DFT deslizante recursiva (estimación de fasores), causal
%     'vmd'         Variational Mode Decomposition (Dragomiretskiy 2014), modo de f0
%     'wavelet'     Eliminación de ruido wavelet (sym8, Bayes); conserva armónicos
%     'ninguno'     sin filtrar (referencia)

p.bw = 5; p.f0 = 60; p.k_sogi = []; p.vmd_k = 4; p.ciclos_demod = 3;
for i = 1:2:numel(varargin), p.(lower(varargin{i})) = varargin{i+1}; end
f0 = p.f0; B = p.bw; Q = f0/B; w0 = 2*pi*f0/fs;
[ea, eb, mu] = clarke_base();
S = struct('Sp', [], 'Sm', [], 'nativo', false, 'causal', true, 'nombre', metodo);

switch lower(metodo)
    case 'ninguno'
        x60 = x - mean(x);  S.causal = false;
    case 'notch2_ff'
        x60 = notch_cuaternion(x, fs, 'caso',1, 'f0',f0, 'Q',Q, 'fasecero',true);
        S.causal = false;
    case 'notch2'
        x60 = notch_cuaternion(x, fs, 'caso',1, 'f0',f0, 'Q',Q, 'fasecero',false);
    case 'bicomplejo'
        [x60, ~, I] = notch_cuaternion(x, fs, 'caso',3, 'f0',f0, 'Q',Q, ...
                                       'fasecero',false, 'desacoplar',true);
        S.Sp = I.Sp; S.Sm = I.Sm; S.nativo = true;
    case 'rls_q'
        [x60, ~, I] = rls_cuaternion(x, fs, 'algebra','cuaternion', 'modelo','general', 'f0',f0, 'Q',Q);
        S.Sp = I.Sp; S.Sm = I.Sm; S.nativo = true;
    case 'rls_bc'
        [x60, ~, I] = rls_cuaternion(x, fs, 'algebra','bicomplejo', 'modelo','secuencias', 'f0',f0, 'Q',Q);
        % el modelo 'secuencias' no estima la secuencia cero a 60 Hz: se agrega
        % con el mismo RLS sobre el eje mu (modelo general) para comparar x60
        [~, ~, I0] = rls_cuaternion(x, fs, 'algebra','bicomplejo', 'modelo','general', 'f0',f0, 'Q',Q);
        x60 = x60 + I0.x0h*mu;
        S.Sp = I.Sp; S.Sm = I.Sm; S.nativo = true;
    case 'butter'
        [b, a] = butter(2, [f0-B/2, f0+B/2]/(fs/2), 'bandpass');
        x60 = filtfilt(b, a, x - mean(x));  S.causal = false;
    case 'fir'
        L = 2*round(1.5*fs/B) + 1;                         % orden ~ 3 fs/B
        h = fir1(L-1, [f0-B/2, f0+B/2]/(fs/2), 'bandpass', kaiser(L, 6));
        h = h / abs(sum(h .* exp(-1i*w0*(0:L-1))));        % ganancia 1 en f0
        y = filter(h, 1, [x; zeros((L-1)/2, 3)]);
        x60 = y((L-1)/2 + (1:size(x,1)), :);  S.causal = false;   % fase lineal compensada
    case 'sogi'
        k = p.k_sogi; if isempty(k), k = B/f0; end
        [x60, ~] = sogi(x, fs, f0, k);
    case 'dsogi'
        k = p.k_sogi; if isempty(k), k = B/f0; end
        za = x*ea.'; zb = x*eb.'; z0 = x*mu.';
        [ya, qa] = sogi(za, fs, f0, k);
        [yb, qb] = sogi(zb, fs, f0, k);
        [y0, ~]  = sogi(z0, fs, f0, k);
        S.Sp = (ya - qb)/2 + 1i*(qa + yb)/2;                % PNSC
        S.Sm = (ya + qb)/2 + 1i*(-qa + yb)/2;
        x60 = ya*ea + yb*eb + y0*mu;  S.nativo = true;
    case 'kalman'
        x60 = kalman_fasor(x, fs, f0, B);
    case 'sdft'
        Nw = round(0.886*fs/B / (fs/f0*p.ciclos_demod)) * round(fs/f0*p.ciclos_demod);
        Nw = max(Nw, round(fs/f0*p.ciclos_demod));         % múltiplo de 3 ciclos (50 muestras)
        n = (0:size(x,1)-1).';
        d = x .* exp(-1i*w0*n);
        P = filter(ones(Nw,1)/Nw, 1, d);                     % DFT deslizante (recursiva)
        x60 = 2*real(P .* exp(1i*w0*n));
        S.Nw = Nw;
    case 'vmd'
        x60 = zeros(size(x));
        for c = 1:3
            [imf, ~, info] = vmd(x(:,c), 'NumIMFs', p.vmd_k);
            fc = info.CentralFrequencies*fs;
            [~, i] = min(abs(fc - f0));
            x60(:,c) = imf(:,i);
        end
        S.causal = false;
    case 'wavelet'
        x60 = zeros(size(x));
        for c = 1:3
            x60(:,c) = wdenoise(x(:,c) - mean(x(:,c)), 'Wavelet', 'sym8', 'DenoisingMethod', 'Bayes');
        end
        S.causal = false;
    otherwise
        error('método desconocido: %s', metodo);
end
if isempty(S.Sp)
    [S.Sp, S.Sm] = secuencias_demod(x60, fs, f0, p.ciclos_demod);
end
end

% ======================================================================
function [y, qy] = sogi(x, fs, f0, k)
% SOGI-QSG discretizado por transformación bilineal con pre-deformación en f0
%   D(s) = k w s/(s^2 + k w s + w^2) (en fase),  Q(s) = k w^2/(s^2 + k w s + w^2)
w = 2*pi*f0;
[bd, ad] = bilinear([k*w 0], [1 k*w w^2], fs, f0);
[bq, aq] = bilinear(k*w^2,   [1 k*w w^2], fs, f0);
x = x - mean(x(1:min(end,round(fs/f0)),:));          % sin conocimiento futuro
y  = filter(bd, ad, x);
qy = filter(bq, aq, x);
end

function y = kalman_fasor(x, fs, f0, B)
% Kalman de fasor rotatorio s(n+1) = R s(n) + w, y = [1 0] s + v, por fase.
% Se usa la ganancia estacionaria; q/r se ajusta para que el polo en lazo
% cerrado tenga el mismo radio que el notch de 1er orden con ancho B.
w0 = 2*pi*f0/fs;
c = 1 - cos(2*pi*B/fs/2); rho = (1+c) - sqrt((1+c)^2 - 1);
A = [cos(w0) -sin(w0); sin(w0) cos(w0)]; C = [1 0];
lo = -20; hi = 5;
for it = 1:60
    q = 10^((lo+hi)/2);
    K = ganancia_kf(A, C, q);
    r = max(abs(eig(A - A*K*C)));
    if r > rho, lo = log10(q); else, hi = log10(q); end
end
y = zeros(size(x));
for ch = 1:3
    s = [0; 0]; xc = x(:,ch);
    for n = 1:numel(xc)
        s = s + K*(xc(n) - C*s);       % actualización
        y(n,ch) = C*s;
        s = A*s;                        % predicción
    end
end
end

function K = ganancia_kf(A, C, q)
P = eye(2);
for it = 1:5000
    Pp = A*P*A' + q*eye(2);
    K  = Pp*C'/(C*Pp*C' + 1);
    Pn = (eye(2) - K*C)*Pp;
    if norm(Pn - P, 'fro') < 1e-13*norm(P,'fro'), P = Pn; break; end
    P = Pn;
end
Pp = A*P*A' + q*eye(2);
K  = Pp*C'/(C*Pp*C' + 1);
end

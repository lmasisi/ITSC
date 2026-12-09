function app = anotador_expertos(raiz_datos, dir_salida)
%ANOTADOR_EXPERTOS  Interfaz para el etiquetado experto del inicio y fin de la
%   falla ITSC en cada adquisición de la base RAW_Signals_SF_25C.
%
%   anotador_expertos              % base en dataset/RAW_Signals_SF_25C
%   anotador_expertos(carpeta)     % otra carpeta con la misma estructura
%   anotador_expertos(carpeta, salida)  % otra carpeta para los CSV
%
%   Flujo de trabajo
%     1. Escriba su número de experto y pulse "Iniciar sesión". Si ese
%        experto ya tiene archivos guardados, se cargan y puede continuar.
%     2. Elija un archivo de la lista (o use Anterior / Siguiente). La lista
%        muestra el estado: ○ pendiente, ✎ en progreso, ✔ confirmado.
%     3. Elija la señal, el filtro, el ancho de banda y las características
%        que quiere visualizar.
%     4. Marque los puntos:
%          - "Agregar inicio" o "Agregar fin" y después clic en la gráfica;
%          - o escriba el tiempo, elija el tipo y pulse "Agregar".
%        Arrastre una línea para moverla, edite el tipo o el tiempo en la
%        tabla, o elimine el punto seleccionado.
%        Una falla que ya estaba presente al iniciar la adquisición se marca
%        sólo con un "fin"; una que sigue al terminar, sólo con un "inicio".
%     5. Pulse "Confirmar archivo". Un registro sin falla se confirma con la
%        casilla "Sin falla" y sin puntos. Si modifica un archivo confirmado,
%        vuelve a "en progreso" hasta que lo confirme de nuevo.
%
%   Cada cambio se guarda de inmediato en resultados/expertos/:
%     experto_NNN_puntos.csv      un renglón por punto (tipo, t_s, muestra)
%     experto_NNN_referencia.csv  un renglón por archivo (estado, inicio, fin,
%                                 censura, sin falla, fecha, comentario)
%   consolidar_expertos.m combina los archivos de todos los expertos.
%
%   Atajos (con Ctrl): Ctrl+I agregar inicio, Ctrl+F agregar fin,
%   Ctrl+Supr eliminar el punto seleccionado, Ctrl+Enter confirmar,
%   Ctrl+→ / Ctrl+← siguiente / anterior. Esc cancela el modo de agregar.
%   Rueda del ratón sobre la gráfica: acercar / alejar en el tiempo.
%
%   app = anotador_expertos(...) devuelve funciones para uso programático
%   (pruebas): app.iniciar(n), app.seleccionar(i), app.agregar(tipo, t),
%   app.mover(j, t), app.eliminar(j), app.sin_falla(tf), app.confirmar(),
%   app.anotaciones(), app.cerrar().

raiz = fileparts(mfilename('fullpath'));
addpath(raiz, fullfile(raiz,'filtros'), fullfile(raiz,'segmentacion'));
if nargin < 1 || isempty(raiz_datos)
    raiz_datos = fullfile(raiz, 'dataset', 'RAW_Signals_SF_25C');
end
if nargin < 2 || isempty(dir_salida)
    dir_salida = fullfile(raiz, 'resultados', 'expertos');
end
dir_out = dir_salida;
fs = 1000;

L = listar(raiz_datos);
nF = numel(L);
if nF == 0, error('anotador_expertos:sinDatos', 'No hay archivos CSV en %s', raiz_datos); end
Rauto = [];
fref = fullfile(raiz, 'resultados', 'referencia.mat');
if exist(fref, 'file'), sR = load(fref); Rauto = sR.R; end

FILTROS = {'notch2_ff','notch2','bicomplejo','rls_q','rls_bc','butter','fir', ...
           'sogi','dsogi','kalman','sdft','vmd','wavelet','ninguno'};
SENALES = {'Corrientes crudas','Fundamental filtrada (x60)','Residuo (x - x60)','Envolvente por fase'};
CARACT  = {'Desbalance |S-|/|S+| [%] (filtro elegido)', 'Envolvente media [A] (filtro elegido)', ...
           'log(E-/E+)', 'log E+', 'log Er (residuo)', 'log Edc', ...
           'Entropía de Shannon', 'Entropía de Rényi H2', 'Entropía de polarización', 'Elipticidad', ...
           'Rizado |q|', 'Curtosis |q|', 'Census: entropía', 'Census: Hamming', 'Permutación: entropía'};
COL_RASGO = [NaN NaN 1:13];           % columna de rasgos_segmentacion
C_INI = [0 0.6 0]; C_FIN = [0.85 0 0];

% ---------------- estado ----------------
ann = vacia();
experto = NaN; k = 1; modo = ''; sel = 0;
arrastre = 0; ax_arr = []; PH = struct('lin', {}, 'txt', {});
cache = cell(nF, 1);
ultimo_dibujado = 0;

% ---------------- interfaz ----------------
fig = uifigure('Name', 'Anotación experta de fallas ITSC', 'Position', [30 30 1520 950]);
fig.WindowKeyPressFcn     = @tecla;
fig.WindowButtonMotionFcn = @movimiento;
fig.WindowButtonUpFcn     = @soltar;
fig.WindowScrollWheelFcn  = @rueda;
fig.CloseRequestFcn       = @(~,~) cerrar();
g = uigridlayout(fig, [1 3]); g.ColumnWidth = {290, '1x', 350};

% --- izquierda: experto y archivos ---
gl = uigridlayout(g, [9 1]);
gl.RowHeight = {22, 30, 22, 22, 26, '1x', 30, 22, 30};
uilabel(gl, 'Text', 'Número de experto', 'FontWeight', 'bold');
ge = uigridlayout(gl, [1 2]); ge.ColumnWidth = {'1x', 120}; ge.Padding = [0 0 0 0];
edExp = uieditfield(ge, 'numeric', 'Limits', [1 999], 'RoundFractionalValues', 'on', ...
                    'Value', 1, 'ValueDisplayFormat', '%03d');
uibutton(ge, 'Text', 'Iniciar sesión', 'ButtonPushedFcn', @(~,~) iniciar(edExp.Value));
lbSes = uilabel(gl, 'Text', 'Sin sesión: escriba su número', 'FontColor', [0.75 0 0]);
uilabel(gl, 'Text', 'Mostrar archivos', 'FontWeight', 'bold');
ddVista = uidropdown(gl, 'Items', {'Todos','Pendientes','En progreso','Confirmados', ...
                     'Con falla (según carpeta)','Sanos (según carpeta)'}, ...
                     'ValueChangedFcn', @(~,~) refrescarLista());
lbArch = uilistbox(gl, 'Items', {}, 'ValueChangedFcn', @(src,~) seleccionar(src.Value));
gn = uigridlayout(gl, [1 2]); gn.Padding = [0 0 0 0];
uibutton(gn, 'Text', '◀ Anterior', 'ButtonPushedFcn', @(~,~) siguiente(-1));
uibutton(gn, 'Text', 'Siguiente ▶', 'ButtonPushedFcn', @(~,~) siguiente(+1));
lbProg = uilabel(gl, 'Text', '');
uibutton(gl, 'Text', 'Abrir carpeta de resultados', 'ButtonPushedFcn', @(~,~) abrirCarpeta());

% --- centro: gráficas ---
gc = uigridlayout(g, [4 1]); gc.RowHeight = {26, '1x', '1x', 22};
lbTit = uilabel(gc, 'Text', '', 'FontWeight', 'bold', 'FontSize', 14);
ax1 = uiaxes(gc); ax2 = uiaxes(gc);
lbCur = uilabel(gc, 'Text', '');
for ax = [ax1 ax2]
    disableDefaultInteractivity(ax);
    axtoolbar(ax, {'zoomin', 'zoomout', 'pan', 'restoreview'});
    ax.ButtonDownFcn = @clicEje;
    grid(ax, 'on'); xlabel(ax, 't [s]');
end
linkaxes([ax1 ax2], 'x');

% --- derecha: visualización, puntos, archivo ---
gr = uigridlayout(g, [3 1]); gr.RowHeight = {360, '1x', 225};
pv = uipanel(gr, 'Title', 'Visualización');
gv = uigridlayout(pv, [8 2]); gv.RowHeight = {22, 22, 22, 22, 16, '1x', 22, 22}; gv.ColumnWidth = {120, '1x'};
gv.RowSpacing = 6;
uilabel(gv, 'Text', 'Señal');
ddSen = uidropdown(gv, 'Items', SENALES, 'ValueChangedFcn', @(~,~) dibujar());
uilabel(gv, 'Text', 'Filtro');
ddFil = uidropdown(gv, 'Items', FILTROS, 'Value', 'notch2_ff', 'ValueChangedFcn', @(~,~) dibujar());
uilabel(gv, 'Text', 'Ancho de banda [Hz]');
edBW = uieditfield(gv, 'numeric', 'Limits', [0.5 50], 'Value', 10, 'ValueChangedFcn', @(~,~) dibujar());
cbFC = uicheckbox(gv, 'Text', 'Fase cero en características', 'Value', true, 'ValueChangedFcn', @(~,~) dibujar());
cbFC.Layout.Column = [1 2];
lc = uilabel(gv, 'Text', 'Características (Ctrl+clic para varias)'); lc.Layout.Row = 5; lc.Layout.Column = [1 2];
lbCar = uilistbox(gv, 'Items', CARACT, 'Multiselect', 'on', 'Value', CARACT(1), ...
                  'ValueChangedFcn', @(~,~) dibujar(), ...
                  'Tooltip', ['Desbalance y envolvente usan el filtro elegido. Las demás ' ...
                              'características (energía, entropía, Census, permutación) usan ' ...
                              'el RLS cuaterniónico con el ancho de banda elegido.']);
lbCar.Layout.Row = 6; lbCar.Layout.Column = [1 2];
cbNorm = uicheckbox(gv, 'Text', 'Normalizar características (z robusto)', 'Value', true, ...
                    'ValueChangedFcn', @(~,~) dibujar());
cbNorm.Layout.Column = [1 2];
cbAuto = uicheckbox(gv, 'Text', 'Mostrar referencia automática (gris)', 'Value', false, ...
                    'ValueChangedFcn', @(~,~) dibujar());
cbAuto.Layout.Column = [1 2];

pp = uipanel(gr, 'Title', 'Puntos del archivo');
gp = uigridlayout(pp, [5 1]); gp.RowHeight = {30, 30, '1x', 30, 30};
g1 = uigridlayout(gp, [1 2]); g1.Padding = [0 0 0 0];
btIni = uibutton(g1, 'Text', 'Agregar inicio (clic)', 'BackgroundColor', [0.82 0.95 0.82], ...
                 'ButtonPushedFcn', @(~,~) armar('inicio'));
btFin = uibutton(g1, 'Text', 'Agregar fin (clic)', 'BackgroundColor', [0.98 0.84 0.84], ...
                 'ButtonPushedFcn', @(~,~) armar('fin'));
g2 = uigridlayout(gp, [1 3]); g2.Padding = [0 0 0 0]; g2.ColumnWidth = {'1x', 80, 80};
edT = uieditfield(g2, 'numeric', 'Limits', [0 5], 'Value', 0, 'ValueDisplayFormat', '%.3f s');
ddT = uidropdown(g2, 'Items', {'inicio', 'fin'});
btAdd = uibutton(g2, 'Text', 'Agregar', 'ButtonPushedFcn', @(~,~) agregar(ddT.Value, edT.Value));
tb = uitable(gp, 'ColumnName', {'#', 'Tipo', 't [s]', 'Muestra'}, ...
             'ColumnEditable', [false true true false], ...
             'ColumnFormat', {'numeric', {'inicio', 'fin'}, 'numeric', 'numeric'}, ...
             'ColumnWidth', {30, 75, 80, 70}, ...
             'CellEditCallback', @editarTabla, 'CellSelectionCallback', @selTabla);
g3 = uigridlayout(gp, [1 3]); g3.Padding = [0 0 0 0];
btDel = uibutton(g3, 'Text', 'Eliminar punto', 'ButtonPushedFcn', @(~,~) eliminar(sel));
btDelAll = uibutton(g3, 'Text', 'Eliminar todos', 'ButtonPushedFcn', @(~,~) eliminarTodos());
uibutton(g3, 'Text', 'Ir al punto', 'ButtonPushedFcn', @(~,~) irPunto());
g4 = uigridlayout(gp, [1 2]); g4.Padding = [0 0 0 0];
uibutton(g4, 'Text', 'Ver todo', 'ButtonPushedFcn', @(~,~) verTodo());
uibutton(g4, 'Text', 'Acercar a los puntos', 'ButtonPushedFcn', @(~,~) verPuntos());

pa = uipanel(gr, 'Title', 'Archivo');
ga = uigridlayout(pa, [5 1]); ga.RowHeight = {22, 18, '1x', 34, 30};
cbSano = uicheckbox(ga, 'Text', 'Sin falla (registro sano)', 'ValueChangedFcn', @(src,~) cambiarSano(src.Value));
uilabel(ga, 'Text', 'Comentario');
taCom = uitextarea(ga, 'ValueChangedFcn', @(src,~) cambiarComentario(src.Value));
btConf = uibutton(ga, 'Text', 'Confirmar archivo', 'FontWeight', 'bold', 'FontSize', 14, ...
                  'BackgroundColor', [0.25 0.55 0.25], 'FontColor', [1 1 1], ...
                  'ButtonPushedFcn', @(~,~) confirmar());
lbEst = uilabel(ga, 'Text', '', 'WordWrap', 'on');

habilitar(false);
refrescarLista();
seleccionar(1);

if nargout > 0
    app = struct('fig', fig, 'archivos', L, 'iniciar', @iniciar, 'seleccionar', @seleccionar, ...
                 'agregar', @agregar, 'mover', @moverPunto, 'eliminar', @eliminar, ...
                 'sin_falla', @cambiarSano, 'confirmar', @confirmar, ...
                 'anotaciones', @obtenerAnotaciones, 'cerrar', @cerrar, 'dir_salida', dir_out, ...
                 'ver', @(sen, fil, bw, car) verProgramatico(sen, fil, bw, car));
end

% =====================================================================
%  sesión y persistencia
% =====================================================================
    function a = vacia()
        a = repmat(struct('t', zeros(0,1), 'tipo', {cell(0,1)}, 'estado', 'pendiente', ...
                          'sin_falla', false, 'fecha', '', 'comentario', ''), nF, 1);
    end

    function iniciar(n)
        if ~isnan(experto), guardar(); end
        experto = round(n);
        ann = vacia();
        cargarExperto();
        lbSes.Text = sprintf('Sesión activa: experto %03d', experto);
        lbSes.FontColor = [0 0.45 0];
        habilitar(true);
        refrescarLista();
        j = find(~strcmp({ann.estado}, 'confirmado'), 1);
        if isempty(j), j = 1; end
        seleccionar(j);
    end

    function [fp, fr] = archivosExperto()
        fp = fullfile(dir_out, sprintf('experto_%03d_puntos.csv', experto));
        fr = fullfile(dir_out, sprintf('experto_%03d_referencia.csv', experto));
    end

    function cargarExperto()
        [fp, fr] = archivosExperto();
        clave = string({L.clase}) + "/" + string({L.archivo});
        if exist(fr, 'file')
            o = detectImportOptions(fr, 'Delimiter', ',', 'TextType', 'string', 'VariableNamingRule', 'preserve');
            o = setvartype(o, {'clase','archivo','estado','inicios_s','fines_s','fecha_confirmacion','comentario'}, 'string');
            Tr = readtable(fr, o);
            for r = 1:height(Tr)
                i = find(clave == Tr.clase(r) + "/" + Tr.archivo(r), 1);
                if isempty(i), continue; end
                ann(i).estado = texto(Tr.estado(r));
                if isempty(ann(i).estado), ann(i).estado = 'pendiente'; end
                ann(i).sin_falla = Tr.sin_falla(r) == 1;
                ann(i).fecha = texto(Tr.fecha_confirmacion(r));
                ann(i).comentario = texto(Tr.comentario(r));
            end
        end
        if exist(fp, 'file')
            o = detectImportOptions(fp, 'Delimiter', ',', 'TextType', 'string', 'VariableNamingRule', 'preserve');
            o = setvartype(o, {'clase','archivo','tipo','estado_archivo'}, 'string');
            Tp = readtable(fp, o);
            for r = 1:height(Tp)
                i = find(clave == Tp.clase(r) + "/" + Tp.archivo(r), 1);
                if isempty(i), continue; end
                ann(i).t(end+1,1) = Tp.t_s(r);
                ann(i).tipo{end+1,1} = char(Tp.tipo(r));
            end
            for i = 1:nF, ordenar(i, 0); end
        end
    end

    function guardar()
        if isnan(experto), return; end
        if ~exist(dir_out, 'dir'), mkdir(dir_out); end
        [fp, fr] = archivosExperto();
        % ---- puntos: un renglón por punto ----
        nP = sum(arrayfun(@(a) numel(a.t), ann));
        P = table('Size', [nP 8], 'VariableTypes', {'double','string','string','double','string','double','double','string'}, ...
                  'VariableNames', {'experto','clase','archivo','punto','tipo','t_s','muestra','estado_archivo'});
        r = 0;
        for i = 1:nF
            for j = 1:numel(ann(i).t)
                r = r + 1;
                P(r,:) = {experto, L(i).clase, L(i).archivo, j, ann(i).tipo{j}, ann(i).t(j), ...
                          round(ann(i).t(j)*fs) + 1, ann(i).estado};
            end
        end
        % ---- referencia: un renglón por archivo ----
        Rt = table('Size', [nF 20], ...
            'VariableTypes', {'double','string','string','double','double','double','string','double', ...
                              'double','double','double','double','double','string','string','double', ...
                              'string','string','string','double'}, ...
            'VariableNames', {'experto','clase','archivo','sevA','sevB','sevC','estado','sin_falla', ...
                              'n_segmentos','ini_s','fin_s','cens_ini','cens_fin','inicios_s','fines_s', ...
                              'consistente','mensaje','fecha_confirmacion','comentario','n_puntos'});
        for i = 1:nF
            [sg, msg] = pares(i);
            if isempty(sg), ini = NaN; fin = NaN; ci = NaN; cf = NaN;
            else, ini = sg(1,1); fin = sg(1,2); ci = sg(1,3); cf = sg(1,4); end
            Rt(i,:) = {experto, L(i).clase, L(i).archivo, L(i).sev(1), L(i).sev(2), L(i).sev(3), ...
                       ann(i).estado, double(ann(i).sin_falla), size(sg,1), ini, fin, ci, cf, ...
                       strjoin(compose('%.3f', sg(:,1).'), ';'), strjoin(compose('%.3f', sg(:,2).'), ';'), ...
                       double(isempty(msg)), msg, ann(i).fecha, ann(i).comentario, numel(ann(i).t)};
        end
        escribir(P, fp);
        escribir(Rt, fr);
    end

    function escribir(Tb, f)
        % escritura atómica: archivo temporal y luego renombrar
        tmp = [f '.tmp'];
        writetable(Tb, tmp, 'FileType', 'text', 'Delimiter', ',', 'Encoding', 'UTF-8');
        movefile(tmp, f, 'f');
    end

    function [sg, msg] = pares(i)
        % segmentos [ini fin cens_ini cens_fin] a partir de los puntos ordenados
        sg = zeros(0, 4); msg = ''; abierto = NaN;
        t = ann(i).t; tp = ann(i).tipo; Tmax = duracion(i);
        for j = 1:numel(t)
            if strcmp(tp{j}, 'inicio')
                if ~isnan(abierto)
                    msg = sprintf('Dos inicios seguidos (%.3f s y %.3f s) sin un fin entre ellos.', abierto, t(j));
                    return
                end
                abierto = t(j);
            else
                if isnan(abierto)
                    if j == 1
                        sg(end+1,:) = [0 t(j) 1 0];            %#ok<AGROW> falla presente desde el inicio
                    else
                        msg = sprintf('Fin en %.3f s sin un inicio previo.', t(j));
                        return
                    end
                else
                    sg(end+1,:) = [abierto t(j) 0 0];          %#ok<AGROW>
                    abierto = NaN;
                end
            end
        end
        if ~isnan(abierto), sg(end+1,:) = [abierto Tmax 0 1]; end % sigue al terminar
    end

% =====================================================================
%  archivos
% =====================================================================
    function refrescarLista()
        v = ddVista.Value; idx = 1:nF;
        est = {ann.estado};
        switch v
            case 'Pendientes',  idx = idx(strcmp(est, 'pendiente'));
            case 'En progreso', idx = idx(strcmp(est, 'en_progreso'));
            case 'Confirmados', idx = idx(strcmp(est, 'confirmado'));
            case 'Con falla (según carpeta)', idx = idx([L.falla]);
            case 'Sanos (según carpeta)',     idx = idx(~[L.falla]);
        end
        it = cell(1, numel(idx));
        for q = 1:numel(idx)
            i = idx(q);
            [~, base] = fileparts(L(i).archivo);
            it{q} = sprintf('%s  %s', simbolo(i), base);
        end
        lbArch.Items = it; lbArch.ItemsData = idx;
        if ismember(k, idx), lbArch.Value = k; end
        lbProg.Text = sprintf('Confirmados %d / %d   ·   en progreso %d', ...
            sum(strcmp(est, 'confirmado')), nF, sum(strcmp(est, 'en_progreso')));
    end

    function s = simbolo(i)
        switch ann(i).estado
            case 'confirmado',  s = '✔';
            case 'en_progreso', s = '✎';
            otherwise,          s = '○';
        end
    end

    function seleccionar(i)
        if isempty(i), return; end
        k = i; modo = ''; sel = 0; arrastre = 0;
        botonesModo();
        leer(k);
        sv = L(k).sev;
        if any(sv), txt = sprintf('falla A %d %%, B %d %%, C %d %%', sv);
        else,       txt = 'sano según carpeta'; end
        lbTit.Text = sprintf('%s / %s   (%s)   [%d de %d]', L(k).clase, L(k).archivo, txt, k, nF);
        if ismember(k, lbArch.ItemsData), lbArch.Value = k; end
        cbSano.Value = ann(k).sin_falla;
        if isempty(ann(k).comentario), taCom.Value = {''}; else, taCom.Value = {ann(k).comentario}; end
        edT.Limits = [0 duracion(k)];
        ultimo_dibujado = 0;
        dibujar();
        tablaActualizar();
        estadoArchivo();
    end

    function siguiente(d)
        idx = lbArch.ItemsData;
        if isempty(idx), return; end
        p = find(idx == k, 1);
        if isempty(p), p = 0; end
        p = min(max(p + d, 1), numel(idx));
        seleccionar(idx(p));
    end

    function leer(i)
        if isempty(cache{i})
            x = readmatrix(L(i).ruta);
            cache{i} = struct('x', x, 'f', containers.Map());
        end
    end

    function T = duracion(i)
        leer(i); T = size(cache{i}.x, 1)/fs;
    end

% =====================================================================
%  señales y características
% =====================================================================
    function [x60, S] = filtrado(i, x, sufijo)
        key = sprintf('%s|%g|%s', ddFil.Value, edBW.Value, sufijo);
        mp = cache{i}.f;
        if isKey(mp, key), v = mp(key); x60 = v.x60; S = v.S; return; end
        [x60, S] = filtrar_fundamental(ddFil.Value, x, fs, 'BW', edBW.Value);
        mp(key) = struct('x60', x60, 'S', S); %#ok<NASGU> (containers.Map es un handle)
    end

    function Z = rasgos(i)
        key = sprintf('rasgos|%g|%d', edBW.Value, cbFC.Value);
        mp = cache{i}.f;
        if isKey(mp, key), Z = mp(key); return; end
        dl = uiprogressdlg(fig, 'Title', 'Calculando', 'Indeterminate', 'on', ...
                           'Message', 'Energía, entropía, Census y permutación (RLS cuaterniónico)...');
        Z = rasgos_segmentacion(cache{i}.x, fs, 'BW', edBW.Value, 'fasecero', cbFC.Value);
        close(dl);
        mp(key) = Z; %#ok<NASGU>
    end

    function v = caracteristica(i, c)
        x = cache{i}.x;
        switch c
            case 1                                         % desbalance con el filtro elegido
                [~, S] = filtrado(i, x, 'dir');
                v = 100*abs(S.Sm)./max(abs(S.Sp), eps);
                if cbFC.Value
                    [~, S2] = filtrado(i, flipud(x(:,[1 3 2])), 'inv');
                    v = (v + flipud(100*abs(S2.Sm)./max(abs(S2.Sp), eps)))/2;
                end
            case 2                                         % envolvente media de x60
                x60 = filtrado(i, x, 'dir');
                v = mean(sqrt(2*movmean(x60.^2, round(3*fs/60))), 2);
            otherwise
                Z = rasgos(i);
                v = Z(:, COL_RASGO(c));
        end
    end

    function dibujar()
        if isempty(cache{k}), leer(k); end
        x = cache{k}.x; N = size(x,1); t = (0:N-1).'/fs;
        mismo = ultimo_dibujado == k;
        xl = ax1.XLim;
        cla(ax1); cla(ax2); title(ax1, ''); title(ax2, '');
        ax1.YLimMode = 'auto'; ax2.YLimMode = 'auto';
        % ---- señal ----
        switch ddSen.Value
            case SENALES{1}, y = x;                                    yl = 'Corriente [A]';
            case SENALES{2}, y = filtrado(k, x, 'dir');                 yl = 'x60 [A]';
            case SENALES{3}, y = x - filtrado(k, x, 'dir');             yl = 'Residuo [A]';
            case SENALES{4}, y = sqrt(2*movmean(x.^2, round(3*fs/60))); yl = 'Envolvente [A]';
        end
        h = plot(ax1, t, y, 'LineWidth', 0.6);
        set(h, 'HitTest', 'off', 'PickableParts', 'none');
        titulo(ax1, h, {'fase A','fase B','fase C'});
        ylabel(ax1, yl);
        % ---- características ----
        cs = lbCar.Value; if ischar(cs), cs = {cs}; end
        nombres = {}; hc = gobjects(0); rng_y = [inf -inf];
        hold(ax2, 'on');
        for q = 1:numel(cs)
            c = find(strcmp(CARACT, cs{q}), 1);
            v = caracteristica(k, c);
            if cbNorm.Value
                m = median(v, 'omitnan'); s = 1.4826*median(abs(v - m), 'omitnan');
                v = (v - m)/max(s, eps);
                v = max(min(v, 60), -60);
            end
            hh = plot(ax2, t, v, 'LineWidth', 1); hc(end+1) = hh; %#ok<AGROW>
            vi = v(t >= 0.15 & t <= N/fs - 0.15);             % sin los extremos ahusados
            rng_y = [min([rng_y(1); vi]) max([rng_y(2); vi])];
            set(hh, 'HitTest', 'off', 'PickableParts', 'none');
            nombres{end+1} = cs{q}; %#ok<AGROW>
        end
        hold(ax2, 'off');
        if ~isempty(nombres)
            titulo(ax2, hc, nombres);
        end
        if cbNorm.Value, ylabel(ax2, 'z robusto'); else, ylabel(ax2, 'valor'); end
        ylim(ax1, ylim(ax1));                           % fija los límites para las líneas de puntos
        if all(isfinite(rng_y)) && diff(rng_y) > 0
            ylim(ax2, rng_y + [-0.1 0.1]*diff(rng_y));      % escala por el interior del registro
        else
            ylim(ax2, ylim(ax2));
        end
        if mismo, xlim(ax1, xl); else, xlim(ax1, [0 N/fs]); end
        ultimo_dibujado = k;
        dibujarAuto();
        dibujarPuntos();
    end

    function dibujarAuto()
        if ~cbAuto.Value || isempty(Rauto), return; end
        r = find(strcmp(Rauto.archivo, L(k).archivo) & strcmp(Rauto.clase, L(k).clase), 1);
        if isempty(r) || ~Rauto.detectada(r), return; end
        for ax = [ax1 ax2]
            xline(ax, [Rauto.ini_s(r) Rauto.fin_s(r)], '--', 'Color', [0.45 0.45 0.45], ...
                  'LineWidth', 1.2, 'HitTest', 'off', 'PickableParts', 'none');
        end
    end

    function dibujarPuntos()
        for q = 1:numel(PH)
            delete(PH(q).lin(isgraphics(PH(q).lin))); delete(PH(q).txt(isgraphics(PH(q).txt)));
        end
        PH = struct('lin', {}, 'txt', {});
        for j = 1:numel(ann(k).t)
            tj = ann(k).t(j);
            if strcmp(ann(k).tipo{j}, 'inicio'), c = C_INI; e = 'I'; else, c = C_FIN; e = 'F'; end
            w = 2 + 2*(j == sel);
            lin = gobjects(1,2); txt = gobjects(1,2); axs = [ax1 ax2];
            for a = 1:2
                yl = axs(a).YLim;
                lin(a) = line(axs(a), [tj tj], yl, 'Color', c, 'LineWidth', w, ...
                              'ButtonDownFcn', @(src,~) empezarArrastre(j, src));
                txt(a) = text(axs(a), tj, yl(2), sprintf(' %s%d', e, j), 'Color', c, ...
                              'FontWeight', 'bold', 'VerticalAlignment', 'top', ...
                              'HitTest', 'off', 'PickableParts', 'none');
            end
            PH(j).lin = lin; PH(j).txt = txt;
        end
    end

    function verProgramatico(sen, fil, bw, car)
        if ~isempty(sen), ddSen.Value = sen; end
        if ~isempty(fil), ddFil.Value = fil; end
        if ~isempty(bw),  edBW.Value = bw;   end
        if ~isempty(car), lbCar.Value = car; end
        dibujar();
    end

% =====================================================================
%  puntos
% =====================================================================
    function ok = puedeEditar()
        ok = ~isnan(experto);
        if ~ok
            uialert(fig, 'Primero escriba su número de experto y pulse "Iniciar sesión".', 'Sin sesión');
        end
    end

    function armar(tipo)
        if ~puedeEditar(), return; end
        if strcmp(modo, tipo), modo = ''; else, modo = tipo; end
        botonesModo();
    end

    function botonesModo()
        btIni.Text = 'Agregar inicio (clic)'; btFin.Text = 'Agregar fin (clic)';
        btIni.FontWeight = 'normal'; btFin.FontWeight = 'normal';
        switch modo
            case 'inicio', btIni.Text = '→ Clic en la gráfica…'; btIni.FontWeight = 'bold';
            case 'fin',    btFin.Text = '→ Clic en la gráfica…'; btFin.FontWeight = 'bold';
        end
    end

    function agregar(tipo, t)
        if ~puedeEditar(), return; end
        T = duracion(k);
        if ~isscalar(t) || ~isfinite(t) || t < 0 || t > T
            uialert(fig, sprintf('El tiempo debe estar entre 0 y %.3f s.', T), 'Tiempo inválido'); return
        end
        t = round(t*fs)/fs;                                 % resolución de una muestra
        ann(k).t(end+1,1) = t; ann(k).tipo{end+1,1} = tipo;
        if ann(k).sin_falla
            ann(k).sin_falla = false; cbSano.Value = false;
        end
        sel = ordenar(k, numel(ann(k).t));
        modificado();
    end

    function moverPunto(j, t)
        if ~puedeEditar() || j < 1 || j > numel(ann(k).t), return; end
        ann(k).t(j) = min(max(round(t*fs)/fs, 0), duracion(k));
        sel = ordenar(k, j);
        modificado();
    end

    function eliminar(j)
        if ~puedeEditar(), return; end
        if isempty(j) || j < 1 || j > numel(ann(k).t)
            uialert(fig, 'Seleccione un punto en la tabla o haga clic cerca de su línea.', 'Sin selección'); return
        end
        ann(k).t(j) = []; ann(k).tipo(j) = [];
        sel = 0;
        modificado();
    end

    function eliminarTodos()
        if ~puedeEditar() || isempty(ann(k).t), return; end
        uiconfirm(fig, sprintf('¿Eliminar los %d puntos de %s?', numel(ann(k).t), L(k).archivo), ...
                  'Eliminar todos', 'Options', {'Eliminar', 'Cancelar'}, 'DefaultOption', 2, ...
                  'CancelOption', 2, 'CloseFcn', @alCerrarEliminar);
    end

    function alCerrarEliminar(~, e)
        if strcmp(e.SelectedOption, 'Eliminar')
            ann(k).t = zeros(0,1); ann(k).tipo = cell(0,1); sel = 0;
            modificado();
        end
    end

    function nueva = ordenar(i, j)
        % ordena por tiempo y devuelve la nueva posición del punto j
        [ann(i).t, o] = sort(ann(i).t(:));
        ann(i).tipo = ann(i).tipo(o); ann(i).tipo = ann(i).tipo(:);
        nueva = find(o == j, 1); if isempty(nueva), nueva = 0; end
    end

    function modificado()
        if strcmp(ann(k).estado, 'confirmado')
            ann(k).fecha = '';
        end
        ann(k).estado = 'en_progreso';
        if isempty(ann(k).t) && ~ann(k).sin_falla && isempty(ann(k).comentario)
            ann(k).estado = 'pendiente';
        end
        guardar();
        dibujarPuntos(); tablaActualizar(); estadoArchivo(); refrescarLista();
    end

    function cambiarSano(v)
        if ~puedeEditar(), cbSano.Value = false; return; end
        if v && ~isempty(ann(k).t)
            cbSano.Value = false;
            uialert(fig, 'Elimine los puntos antes de marcar el registro como sin falla.', 'Hay puntos');
            return
        end
        ann(k).sin_falla = logical(v); cbSano.Value = logical(v);
        modificado();
    end

    function cambiarComentario(v)
        if isnan(experto), return; end
        ann(k).comentario = strjoin(strtrim(cellstr(v)), ' | ');
        if strcmp(ann(k).estado, 'pendiente'), ann(k).estado = 'en_progreso'; end
        guardar(); refrescarLista();
    end

    function confirmar()
        if ~puedeEditar(), return; end
        [~, msg] = pares(k);
        if ~isempty(msg)
            uialert(fig, msg, 'Puntos inconsistentes'); return
        end
        if ~ann(k).sin_falla && isempty(ann(k).t)
            uiconfirm(fig, 'El archivo no tiene puntos. ¿Confirmarlo como SIN FALLA?', 'Sin puntos', ...
                      'Options', {'Sí, sin falla', 'Cancelar'}, 'DefaultOption', 2, 'CancelOption', 2, ...
                      'CloseFcn', @alCerrarSinPuntos);
            return
        end
        hacerConfirmar();
    end

    function alCerrarSinPuntos(~, e)
        if strcmp(e.SelectedOption, 'Sí, sin falla')
            ann(k).sin_falla = true; cbSano.Value = true;
            hacerConfirmar();
        end
    end

    function hacerConfirmar()
        ann(k).estado = 'confirmado';
        ann(k).fecha = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
        guardar();
        refrescarLista(); estadoArchivo();
        % siguiente archivo no confirmado (en el orden de la lista)
        idx = lbArch.ItemsData; p = find(idx == k, 1); if isempty(p), p = 0; end
        orden = [idx(p+1:end) idx(1:p)];
        j = orden(find(~strcmp({ann(orden).estado}, 'confirmado'), 1));
        if isempty(j)
            uialert(fig, 'Todos los archivos de la lista están confirmados.', 'Terminado', 'Icon', 'success');
        else
            seleccionar(j);
        end
    end

    function tablaActualizar()
        n = numel(ann(k).t);
        d = cell(n, 4);
        for j = 1:n
            d(j,:) = {j, ann(k).tipo{j}, ann(k).t(j), round(ann(k).t(j)*fs) + 1};
        end
        tb.Data = d;
        if sel > 0 && sel <= n
            tb.Selection = [sel 1];
        end
    end

    function estadoArchivo()
        [sg, msg] = pares(k);
        switch ann(k).estado
            case 'confirmado',  s = sprintf('✔ Confirmado (%s).', ann(k).fecha); c = [0 0.45 0];
            case 'en_progreso', s = '✎ En progreso: falta confirmar.';           c = [0.75 0.45 0];
            otherwise,          s = '○ Pendiente.';                               c = [0.3 0.3 0.3];
        end
        if ~isempty(msg)
            s = [s ' ⚠ ' msg]; c = [0.8 0 0];
        elseif ann(k).sin_falla
            s = [s ' Sin falla.'];
        elseif ~isempty(sg)
            s = [s sprintf(' %d segmento(s): ', size(sg,1)) ...
                 strjoin(compose('[%.3f, %.3f] s', sg(:,1), sg(:,2)), ', ')];
        end
        lbEst.Text = s; lbEst.FontColor = c;
    end

    function editarTabla(src, e)
        if isnan(experto), tablaActualizar(); return; end
        r = e.Indices(1); c = e.Indices(2);
        switch c
            case 2
                ann(k).tipo{r} = char(e.NewData);
                sel = r;
            case 3
                v = e.NewData;
                T = duracion(k);
                if ~isnumeric(v) || ~isscalar(v) || ~isfinite(v) || v < 0 || v > T
                    src.Data{r, 3} = e.PreviousData;
                    uialert(fig, sprintf('El tiempo debe estar entre 0 y %.3f s.', T), 'Tiempo inválido');
                    return
                end
                ann(k).t(r) = round(v*fs)/fs;
                sel = ordenar(k, r);
        end
        modificado();
    end

    function selTabla(~, e)
        if isempty(e.Indices), return; end
        nuevo = e.Indices(1,1);
        if nuevo ~= sel, sel = nuevo; dibujarPuntos(); end
    end

% =====================================================================
%  ratón y teclado
% =====================================================================
    function clicEje(src, e)
        t = e.IntersectionPoint(1);
        if ~isempty(modo)
            tipo = modo; modo = ''; botonesModo();
            agregar(tipo, t);
            return
        end
        % sin modo: selecciona el punto más cercano (a menos del 1 % de la vista)
        if isempty(ann(k).t), return; end
        [dm, j] = min(abs(ann(k).t - t));
        if dm < 0.01*diff(src.XLim)
            sel = j; dibujarPuntos(); tablaActualizar();
        end
    end

    function empezarArrastre(j, src)
        if isnan(experto) || ~isempty(modo), return; end
        arrastre = j; ax_arr = src.Parent; sel = j;
        set(PH(j).lin, 'LineWidth', 4);
    end

    function movimiento(~, ~)
        if arrastre > 0 && ~isempty(ax_arr)
            t = min(max(ax_arr.CurrentPoint(1,1), 0), duracion(k));
            set(PH(arrastre).lin, 'XData', [t t]);
            for a = 1:2, PH(arrastre).txt(a).Position(1) = t; end
            lbCur.Text = sprintf('Moviendo punto %d: t = %.3f s', arrastre, t);
            return
        end
        ax = ejeBajoCursor();
        if isempty(ax), lbCur.Text = ''; return; end
        t = ax.CurrentPoint(1,1);
        lbCur.Text = sprintf('t = %.3f s   (muestra %d)%s', t, round(t*fs) + 1, ...
                             ternario(~isempty(modo), sprintf('   ·   clic para agregar %s', modo), ''));
    end

    function soltar(~, ~)
        if arrastre > 0
            j = arrastre; arrastre = 0;
            t = PH(j).lin(1).XData(1);
            moverPunto(j, t);
        end
    end

    function rueda(~, e)
        ax = ejeBajoCursor();
        if isempty(ax), return; end
        t = ax.CurrentPoint(1,1); xl = ax.XLim; T = duracion(k);
        f = 1.25^e.VerticalScrollCount;
        nl = t + (xl - t)*f;
        if diff(nl) > T, nl = [0 T]; end
        nl = nl - min(0, nl(1)); nl = nl - max(0, nl(2) - T);
        if diff(nl) > 0.01, xlim(ax1, nl); end
    end

    function ax = ejeBajoCursor()
        ax = [];
        for a = [ax1 ax2]
            p = a.CurrentPoint(1, 1:2);
            if p(1) >= a.XLim(1) && p(1) <= a.XLim(2) && p(2) >= a.YLim(1) && p(2) <= a.YLim(2)
                ax = a; return
            end
        end
    end

    function tecla(~, e)
        if strcmp(e.Key, 'escape'), modo = ''; botonesModo(); return; end
        if ~any(strcmp(e.Modifier, 'control')), return; end
        switch e.Key
            case 'i',          armar('inicio');
            case 'f',          armar('fin');
            case 'delete',     eliminar(sel);
            case 'return',     confirmar();
            case 'rightarrow', siguiente(+1);
            case 'leftarrow',  siguiente(-1);
        end
    end

    function irPunto()
        if sel < 1 || sel > numel(ann(k).t), return; end
        t = ann(k).t(sel); T = duracion(k);
        xlim(ax1, [max(0, t - 0.25) min(T, t + 0.25)]);
    end

    function verTodo()
        xlim(ax1, [0 duracion(k)]);
    end

    function verPuntos()
        if isempty(ann(k).t), verTodo(); return; end
        T = duracion(k);
        xlim(ax1, [max(0, min(ann(k).t) - 0.3) min(T, max(ann(k).t) + 0.3)]);
    end

% =====================================================================
%  varios
% =====================================================================
    function habilitar(on)
        e = ternario(on, 'on', 'off');
        set([btIni btFin btAdd btDel btDelAll btConf cbSano taCom edT ddT tb], 'Enable', e);
    end

    function a = obtenerAnotaciones()
        a = ann;
    end

    function abrirCarpeta()
        if ~exist(dir_out, 'dir'), mkdir(dir_out); end
        if ispc, winopen(dir_out); else, uialert(fig, dir_out, 'Carpeta de resultados', 'Icon', 'info'); end
    end

    function cerrar()
        try guardar(); catch err
            warning('anotador_expertos:guardar', 'No se pudo guardar: %s', err.message);
        end
        delete(fig);
    end
end

% ======================================================================
function L = listar(raiz)
% lista los CSV de la base sin leerlos (la lectura se hace al seleccionarlos)
dd = dir(raiz);
dd = dd([dd.isdir] & ~startsWith({dd.name}, '.'));
L = struct('ruta', {}, 'archivo', {}, 'clase', {}, 'sev', {}, 'falla', {});
for i = 1:numel(dd)
    ff = dir(fullfile(raiz, dd(i).name, '*.csv'));
    for j = 1:numel(ff)
        q = numel(L) + 1;
        L(q).ruta = fullfile(ff(j).folder, ff(j).name);
        L(q).archivo = ff(j).name;
        L(q).clase = dd(i).name;
        t = regexp(dd(i).name, 'A(\d)_B(\d)_C(\d)', 'tokens', 'once');
        if isempty(t), L(q).sev = [0 0 0]; else, L(q).sev = 10*cellfun(@str2double, t); end
        L(q).falla = any(L(q).sev > 0);
    end
end
end

function titulo(ax, h, nombres)
% título con el nombre de cada curva en su color (sustituye a la leyenda,
% que en uiaxes dentro de uigridlayout altera la distribución)
s = '';
for i = 1:numel(h)
    c = h(i).Color;
    s = [s sprintf('\\color[rgb]{%.2f,%.2f,%.2f}%s     ', c, strrep(strrep(nombres{i}, '_', '\_'), '^', '\^'))]; %#ok<AGROW>
end
title(ax, s, 'Interpreter', 'tex', 'FontSize', 10, 'FontWeight', 'normal');
end

function s = texto(v)
if ismissing(v), s = ''; else, s = char(v); end
end

function v = ternario(c, a, b)
if c, v = a; else, v = b; end
end

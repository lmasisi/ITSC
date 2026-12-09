function [C, E] = consolidar_expertos(dir_exp)
%CONSOLIDAR_EXPERTOS  Combina las anotaciones de varios expertos.
%
%   [C, E] = consolidar_expertos()           % resultados/expertos
%   [C, E] = consolidar_expertos(carpeta)
%
%   Lee todos los experto_NNN_referencia.csv generados por anotador_expertos
%   y usa sólo los archivos CONFIRMADOS.
%
%   C (un renglón por archivo de la base) -> resultados/expertos/consenso.csv
%     n_expertos         expertos que confirmaron el archivo
%     votos_falla        cuántos marcaron falla (no "sin falla")
%     acuerdo_presencia  fracción de expertos que coincide con la mayoría
%     falla_consenso     1 si la mayoría marcó falla (empate -> 1, se revisa)
%     ini_s, fin_s       mediana de los expertos que marcaron falla
%                        (primer segmento de cada experto)
%     rango_ini_ms, rango_fin_ms  max - min entre expertos (dispersión)
%     multi_segmento     1 si algún experto marcó más de un segmento
%     cens_ini, cens_fin censura por mayoría
%     ini_auto_s, fin_auto_s, dif_ini_auto_ms, dif_fin_auto_ms  comparación
%                        con la referencia automática (resultados/referencia.mat)
%     expertos           lista de expertos que confirmaron
%
%   E (un renglón por experto) -> resultados/expertos/resumen_expertos.csv
%     confirmados, sesgo y error absoluto mediano de inicio/fin respecto al
%     consenso de los DEMÁS expertos (dejando uno fuera) y respecto a la
%     referencia automática, y acuerdo de presencia con la mayoría.

raiz = fileparts(mfilename('fullpath'));
if nargin < 1, dir_exp = fullfile(raiz, 'resultados', 'expertos'); end
ff = dir(fullfile(dir_exp, 'experto_*_referencia.csv'));
if isempty(ff), error('consolidar_expertos:sinArchivos', 'No hay archivos de expertos en %s', dir_exp); end

A = table();
for i = 1:numel(ff)
    f = fullfile(ff(i).folder, ff(i).name);
    o = detectImportOptions(f, 'Delimiter', ',', 'TextType', 'string', 'VariableNamingRule', 'preserve');
    o = setvartype(o, {'clase','archivo','estado','inicios_s','fines_s','fecha_confirmacion','comentario','mensaje'}, 'string');
    A = [A; readtable(f, o)]; %#ok<AGROW>
end
A = A(A.estado == "confirmado", :);
A.clave = A.clase + "/" + A.archivo;

% referencia automática (opcional)
Ra = [];
fr = fullfile(raiz, 'resultados', 'referencia.mat');
if exist(fr, 'file')
    s = load(fr); Ra = s.R; Ra.clave = string(Ra.clase) + "/" + string(Ra.archivo);
end

% ---------------- consenso por archivo ----------------
claves = unique(A.clave, 'stable');
n = numel(claves);
C = table('Size', [n 19], ...
    'VariableTypes', {'string','string','double','double','double','double','double','double', ...
                      'double','double','double','double','double','double','double','double', ...
                      'double','double','string'}, ...
    'VariableNames', {'clase','archivo','n_expertos','votos_falla','acuerdo_presencia','falla_consenso', ...
                      'ini_s','fin_s','rango_ini_ms','rango_fin_ms','multi_segmento','cens_ini','cens_fin', ...
                      'ini_auto_s','fin_auto_s','dif_ini_auto_ms','dif_fin_auto_ms','falla_auto','expertos'});
for i = 1:n
    a = A(A.clave == claves(i), :);
    ne = height(a); vf = sum(a.sin_falla == 0);
    fc = vf >= ne/2;
    con = a(a.sin_falla == 0 & a.n_segmentos > 0, :);
    if fc && height(con) > 0
        ini = median(con.ini_s); fin = median(con.fin_s);
        ri = 1000*(max(con.ini_s) - min(con.ini_s)); rf = 1000*(max(con.fin_s) - min(con.fin_s));
        ci = double(mean(con.cens_ini) > 0.5); cf = double(mean(con.cens_fin) > 0.5);
    else
        ini = NaN; fin = NaN; ri = NaN; rf = NaN; ci = NaN; cf = NaN;
    end
    ia = NaN; fa = NaN; da = NaN;
    if ~isempty(Ra)
        r = find(Ra.clave == claves(i), 1);
        if ~isempty(r)
            da = double(Ra.detectada(r));
            if Ra.detectada(r), ia = Ra.ini_s(r); fa = Ra.fin_s(r); end
        end
    end
    C(i,:) = {a.clase(1), a.archivo(1), ne, vf, max(vf, ne - vf)/ne, double(fc), ini, fin, ri, rf, ...
              double(any(a.n_segmentos > 1)), ci, cf, ia, fa, 1000*(ini - ia), 1000*(fin - fa), da, ...
              strjoin(compose('%03d', sort(a.experto).'), ';')};
end
writetable(C, fullfile(dir_exp, 'consenso.csv'));

% ---------------- resumen por experto ----------------
ids = unique(A.experto).';
E = table();
for e = ids
    mi = A(A.experto == e, :);
    d_ini = nan(height(mi),1); d_fin = d_ini; da_ini = d_ini; da_fin = d_ini; acu = d_ini;
    for r = 1:height(mi)
        otros = A(A.clave == mi.clave(r) & A.experto ~= e, :);
        if height(otros) > 0
            vf = sum(otros.sin_falla == 0);
            acu(r) = double((mi.sin_falla(r) == 0) == (vf >= height(otros)/2));
            oc = otros(otros.sin_falla == 0 & otros.n_segmentos > 0, :);
            if mi.sin_falla(r) == 0 && mi.n_segmentos(r) > 0 && height(oc) > 0
                d_ini(r) = mi.ini_s(r) - median(oc.ini_s);
                d_fin(r) = mi.fin_s(r) - median(oc.fin_s);
            end
        end
        if ~isempty(Ra) && mi.sin_falla(r) == 0 && mi.n_segmentos(r) > 0
            q = find(Ra.clave == mi.clave(r), 1);
            if ~isempty(q) && Ra.detectada(q)
                if mi.cens_ini(r) == 0 && ~Ra.cens_ini(q), da_ini(r) = mi.ini_s(r) - Ra.ini_s(q); end
                if mi.cens_fin(r) == 0 && ~Ra.cens_fin(q), da_fin(r) = mi.fin_s(r) - Ra.fin_s(q); end
            end
        end
    end
    E = [E; table(e, height(mi), sum(mi.sin_falla == 1), ...
        1000*median(d_ini, 'omitnan'), 1000*median(abs(d_ini), 'omitnan'), ...
        1000*median(d_fin, 'omitnan'), 1000*median(abs(d_fin), 'omitnan'), ...
        100*mean(acu, 'omitnan'), ...
        1000*median(da_ini, 'omitnan'), 1000*median(abs(da_ini), 'omitnan'), ...
        1000*median(da_fin, 'omitnan'), 1000*median(abs(da_fin), 'omitnan'), ...
        'VariableNames', {'experto','confirmados','sin_falla', ...
        'sesgo_ini_vs_otros_ms','err_ini_vs_otros_ms','sesgo_fin_vs_otros_ms','err_fin_vs_otros_ms', ...
        'acuerdo_presencia_pct', ...
        'sesgo_ini_vs_auto_ms','err_ini_vs_auto_ms','sesgo_fin_vs_auto_ms','err_fin_vs_auto_ms'})]; %#ok<AGROW>
end
writetable(E, fullfile(dir_exp, 'resumen_expertos.csv'));

fprintf('%d expertos, %d archivos confirmados por al menos uno.\n', numel(ids), n);
m = C.n_expertos >= 2 & C.falla_consenso == 1;
if any(m)
    fprintf('Dispersión entre expertos (archivos con >= 2): inicio mediana %.1f ms, fin mediana %.1f ms.\n', ...
        median(C.rango_ini_ms(m), 'omitnan'), median(C.rango_fin_ms(m), 'omitnan'));
end
disp(E);
end

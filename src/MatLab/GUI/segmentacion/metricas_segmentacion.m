function T = metricas_segmentacion(nombre, ini, fin, hay, score, R)
%METRICAS_SEGMENTACION  Una fila de métricas de segmentación contra la referencia.
%
%   T = metricas_segmentacion(nombre, ini, fin, hay, score, R)
%
%   ini, fin, hay, score: 1 x nD (predicciones por registro, en s)
%   R: tabla de referencia (generar_referencia.m)
%
%   Errores de inicio/fin [ms] sólo en bordes no censurados; IoU sobre los
%   registros con falla (0 si no se detectó); falsas alarmas en HLT; fallas no
%   detectadas; AUC de Mann-Whitney del tamaño de efecto.

F  = R.detectada(:).'; ci = ~R.cens_ini(:).'; cf = ~R.cens_fin(:).';
ri = R.ini_s(:).'; rf = R.fin_s(:).';
ok = F & hay;
ei = nan(size(ini)); ef = ei; iou = zeros(size(ini));
ei(ok) = ini(ok) - ri(ok);
ef(ok) = fin(ok) - rf(ok);
a = max(ini, ri); b = min(fin, rf);
iou(ok) = max(0, b(ok) - a(ok)) ./ (max(fin(ok), rf(ok)) - min(ini(ok), ri(ok)));

T = table(string(nombre), 'VariableNames', {'config'});
T.err_ini_med_ms = 1000*median(abs(ei(F & ci)), 'omitnan');
T.err_ini_p90_ms = 1000*prctile(abs(ei(F & ci)), 90);
T.err_fin_med_ms = 1000*median(abs(ef(F & cf)), 'omitnan');
T.err_fin_p90_ms = 1000*prctile(abs(ef(F & cf)), 90);
T.IoU_media      = mean(iou(F));
T.pct_IoU90      = 100*mean(iou(F) >= 0.9);
T.falsas_HLT     = sum(hay(~F));
T.no_detectadas  = sum(~hay(F));
sc = score; sc(isnan(sc)) = -inf;
pos = sc(F); neg = sc(~F); A = 0;
for i = 1:numel(pos), A = A + sum(pos(i) > neg) + 0.5*sum(pos(i) == neg); end
T.AUC = A/(numel(pos)*numel(neg));
end

% Ejecuta legacy/main_final_2020/Main.m sin interfaz grafica en GNU Octave.
% - Copia el codigo a una carpeta temporal y reemplaza PLT1..PLT3_1 por funciones vacias
%   (son solo graficas; usan APIs de MATLAB no disponibles en Octave).
% - Las funciones de octave_compat/ cubren string, legend('NumColumns'), round(x,n), etc.
% - Guarda la respuesta en frecuencia y el DI del arreglo y calcula el RMSE frente a la referencia.
% Uso:  octave --no-gui legacy/validacion_2026/ejecutar_main_octave.m   (~20 min, ~4 GB RAM)
here = fileparts(mfilename('fullpath'));
setenv('VAL_HERE', here);
tmp = tempname(); mkdir(tmp); setenv('VAL_TMP', tmp);
copyfile(fullfile(here, '..', 'main_final_2020', '*.m'), tmp);
for p = {'PLT1','PLT2','PLT2_1','PLT3','PLT3_1'}
  fid = fopen(fullfile(tmp, [p{1} '.m']), 'w');
  fprintf(fid, 'function %s(varargin)\n%% stub: graficas omitidas\nend\n', p{1}); fclose(fid);
end
for d = {'Equal Sources','Different Sources ALL','Different Sources Bl','Different Sources Re', ...
         'Different Sources Mms','Different Sources Cmc','Different Sources Rmc', ...
         'Differences Frequency Response','Differences Directivity Index', ...
         'Differences Synthesized Field','Differences Directivity Plot'}
  mkdir(fullfile(tmp, d{1}));
end
addpath(fullfile(here, 'octave_compat')); cd(tmp);
set(0, 'defaultfigurevisible', 'off');
setenv('VAL_T0', num2str(time()));
try
  Main; setenv('VAL_ST', 'OK');
catch err
  setenv('VAL_ST', ['ERROR: ' err.message]);
  for s = err.stack', printf('  en %s:%d\n', s.name, s.line); end
end
printf('ESTADO=%s  TIEMPO=%.0f s\n', getenv('VAL_ST'), time() - str2double(getenv('VAL_T0')));
if exist('AllFrequencyResponsesTs', 'var')
  TS = {'Iguales','Todos','Bl','Re','Mms','Cmc','Rmc'};
  ref = AllFrequencyResponsesTs(1,:,1); b = f >= 100 & f <= 20000;
  printf('RMSE respuesta en frecuencia (eje, 1 m) vs referencia, 100 Hz-20 kHz [dB]:\n');
  for t = 1:7
    e = zeros(1, NumIter);
    for it = 1:NumIter, d = AllFrequencyResponsesTs(t,:,it) - ref; e(it) = sqrt(mean(d(b).^2)); end
    printf('  %-8s %s\n', TS{t}, sprintf('%.3f ', e));
  end
  % (los arreglos completos ocupan ~1,8 GB en memoria; no se guardan)
end

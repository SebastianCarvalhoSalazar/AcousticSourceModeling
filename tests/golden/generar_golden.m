% Genera tests/golden/legacy_srcmodeling_peerless_l*.csv con el SrcModeling.m original.
% Uso (desde la raiz del repositorio): REPO=$PWD octave --no-gui -q tests/golden/generar_golden.m
R = getenv('REPO'); addpath([R '/legacy/main_final_2020']);
Bl=1.93;Re=3.4;Le=0.02e-3;Mms=0.0014;Cmc=0.9077e-3;Rmc=0.4282;Sd=0.00152;
for L = [0 0.207]
  [f,~,ZE,~,~,~,~,~,~,~,~,~,~,~,U0,V_U0,X,ka,~,~,~,~,~,~,~,P1m] = SrcModeling(1,Bl,Re,Le,Mms,Cmc,Rmc,Sd,L,2.83);
  % PZAM = V_U0 .* Zam ; recompute PZAM from V/A11 is internal; export ZE, V_U0 (vol. velocity) and P1m
  idx = 1:7:numel(f);
  M = [f(idx)' real(ZE(idx))' imag(ZE(idx))' real(V_U0(idx))' imag(V_U0(idx))' P1m(idx)'];
  fn = sprintf('%s/tests/golden/legacy_srcmodeling_peerless_l%03d.csv', R, round(L*1000));
  fid=fopen(fn,'w'); fprintf(fid,'# Octave 8.4 legacy/main_final_2020/SrcModeling.m, Peerless TA6FD00-04 values of Main.m, Vg=2.83 V, l=%.3f m\n# f_Hz,ZE_re,ZE_im,Umouth_re,Umouth_im,SPL_1m_dB (Umouth = PZAM/Zam = mouth volume velocity, RMS phasor, m^3/s)\n', L);
  fprintf(fid,'%.10g,%.17g,%.17g,%.17g,%.17g,%.17g\n', M'); fclose(fid);
end

% Tubo de 1,03 m: Lossles_And_Lossly_Transmission_Line.m original, sin modificar, con las
% funciones de compatibilidad de legacy/validacion_2026/octave_compat (xline, immse, ...).
addpath([R '/legacy/validacion_2026/octave_compat']);
set(0, 'defaultfigurevisible', 'off');
cd([R '/legacy/validacion_ver10_2020']);
run('Lossles_And_Lossly_Transmission_Line.m');  % hace clear y redefine R = 8.31
close all; R = getenv('REPO');
idx = 1:7:numel(f);
M = [f(idx)' PMdB(idx)' PMDdB(idx)' prdB(idx)' prDdB(idx)'];
fid = fopen([R '/tests/golden/legacy_tubo_103.csv'], 'w');
fprintf(fid, '# Octave 8.4 legacy/validacion_ver10_2020/Lossles_And_Lossly_Transmission_Line.m (source_data.mat, measured_data.mat)\n# f_Hz,PM_lossless_dB,PM_viscous_dB,Pfar_lossless_dB,Pfar_viscous_dB (re 20 uPa)\n');
fprintf(fid, '%.10g,%.17g,%.17g,%.17g,%.17g\n', M'); fclose(fid);

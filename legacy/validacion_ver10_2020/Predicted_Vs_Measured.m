%% MEDICIONES REW GUIA DE ONDA 20.7CM/5gr (EJECUTAR MATRIZ_TOTAL CON EL VECTOR F CORRESPONDIENTE)

close all 

ZE_LOAD_20CM = load('ZE_Tubo_20.6CM.txt');
M = 60:59444; % Intervalo de Frecuencias
Magnitude_Difference = abs(ZE_LOAD_20CM(M,2))-abs(ZE');
Phase_Difference = ZE_LOAD_20CM(M,3) - ((Phase_ZE'*180)/pi);

figure()
semilogx(ZE_LOAD_20CM(M,1),ZE_LOAD_20CM(M,2),'b')
hold on
semilogx(f,abs(ZE),'k--')
semilogx(f,Magnitude_Difference,'r')
title('Frquency Spetrum of the Electrical Impedance with out Box (Dayton Audio PC68-4-1/2'')','fontname','Times','fontweight','bold','FontSize', 13)
xlabel('Frequency (Hz)','fontname','Times','fontweight','bold','FontSize', 12)
ylabel('Electrical impedance (\Omega)','fontname','Times','fontweight','bold','FontSize', 12)
legend('Measured','Predicted','Difference')
xlim([min(f) max(f)])
grid on
hold off

figure()
subplot(211)
semilogx(ZE_LOAD_20CM(M,1),ZE_LOAD_20CM(M,3),'r')
hold on
semilogx(f,(Phase_ZE*180)/pi,'k--')
title('Phase of the Electrical Impedance with out Box (Dayton Audio PC68-4-1/2'')','fontname','Times','fontweight','bold','FontSize', 13)
xlabel('Frequency (Hz)','fontname','Times','fontweight','bold','FontSize', 12)
ylabel('Deg (°)','fontname','Times','fontweight','bold','FontSize', 12)
xlim([min(f) max(f)])
legend('Measured','Predicted')
grid on
hold off

subplot(212)
semilogx(f,Phase_Difference,'b')
title('Difference Between the Predicted and Measured Phase of the Electrical Impedance with out Box (Dayton Audio PC68-4-1/2'')','fontname','Times','fontweight','bold','FontSize', 13)
xlabel('Frequency (Hz)','fontname','Times','fontweight','bold','FontSize', 12)
ylabel('Deg (°)','fontname','Times','fontweight','bold','FontSize', 12)
xlim([min(f) max(f)])
legend('Difference')
grid on

% immse(abs(ZE_LOAD_20CM(M,2)),abs(ZE'))
% immse(ZE_LOAD_20CM(M,3),Phase_ZE')

%% MEDICIONES REW AIRE LIBRE 5gr (EJECUTAR MATRIZ_TOTAL CON EL VECTOR F CORRESPONDIENTE)
close all 

ZE_AIRE_LIBRE = load('ZE_Aire_Libre_5gr.txt');
M = 60:59444; % Intervalo de Frecuencias
Magnitude_Difference = abs(ZE_AIRE_LIBRE(M,2))-abs(ZE');
Phase_Difference = ZE_AIRE_LIBRE(M,3) - (Phase_ZE'*180)/pi;

figure()
semilogx(ZE_AIRE_LIBRE(M,1),ZE_AIRE_LIBRE(M,2),'b')
hold on
semilogx(f,abs(ZE),'k--')
semilogx(f,Magnitude_Difference,'r')
title('Frquency Spetrum of the Electrical Impedance with out Box (Dayton Audio PC68-4-1/2'')','fontname','Times','fontweight','bold','FontSize', 13)
xlabel('Frequency (Hz)','fontname','Times','fontweight','bold','FontSize', 12)
ylabel('Electrical impedance (\Omega)','fontname','Times','fontweight','bold','FontSize', 12)
legend('Measured','Predicted','Difference')
xlim([min(f) max(f)])
grid on
hold off

figure()
subplot(211)
semilogx(ZE_AIRE_LIBRE(M,1),ZE_AIRE_LIBRE(M,3),'r')
hold on
semilogx(f,(Phase_ZE*180)/pi,'k--')
title('Phase of the Electrical Impedance with out Box (Dayton Audio PC68-4-1/2'')','fontname','Times','fontweight','bold','FontSize', 13)
xlabel('Frequency (Hz)','fontname','Times','fontweight','bold','FontSize', 12)
ylabel('Deg (°)','fontname','Times','fontweight','bold','FontSize', 12)
xlim([min(f) max(f)])
legend('Measured','Predicted')
grid on
hold off

subplot(212)
plot(f,Phase_Difference,'b')
title('Difference Between the Predicted and Measured Phase of the Electrical Impedance with out Box (Dayton Audio PC68-4-1/2'')','fontname','Times','fontweight','bold','FontSize', 13)
xlabel('Frequency (Hz)','fontname','Times','fontweight','bold','FontSize', 12)
ylabel('Deg (°)','fontname','Times','fontweight','bold','FontSize', 12)
xlim([min(f) max(f)])
legend('Difference')
grid on

immse(abs(ZE_AIRE_LIBRE(M,2)),abs(ZE'))
immse(ZE_AIRE_LIBRE(M,3),Phase_ZE')


%% DATASHEET VS MODELO (EJECUTAR MATRIZ_TOTAL CON EL VECTOR F CORRESPONDIENTE)

close all

ZE_DATASHET = load('PC68-4_dats.txt');


figure()
yyaxis left
semilogx(ZE_DATASHET(:,1),ZE_DATASHET(:,2),'b'),grid on
title('Magnitude Diagram (Datasheet Vs Model)','Fontname','Times','FontSize', 12.5)
ylabel('Electrical Impedance (\Omega)','Fontname','Times','FontSize', 12,'fontweight','bold')
xlabel('Frequency (Hz)','Fontname','Times','FontSize', 12,'fontweight','bold')
ylim([0 20])
yyaxis right
semilogx(f,abs(ZE),'r--'),grid on
ylabel('Electrical Impedance (\Omega)','Fontname','Times','FontSize', 12,'fontweight','bold')
ylim([0 20])
hold off
legend('Datasheet','Predicted')

figure()
yyaxis left

semilogx(ZE_DATASHET(:,1),ZE_DATASHET(:,3),'b'),grid on
title('Phase Diagram (Datasheet Vs Model)','Fontname','Times','FontSize', 12.5)
ylabel('Phase (deg)','Fontname','Times','FontSize', 12,'fontweight','bold')
xlabel('Frequency (Hz)','Fontname','Times','FontSize', 12,'fontweight','bold')
ylim([-50 50])
yyaxis right
semilogx(f,(Phase_ZE*180)/pi,'r--'),grid on
ylabel('Phase (Deg)','Fontname','Times','FontSize', 12,'fontweight','bold')
ylim([-50 50])
hold off
legend('Datasheet','Predicted')


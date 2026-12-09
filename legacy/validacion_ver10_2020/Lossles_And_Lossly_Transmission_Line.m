clear;clc;

load('source_data.mat');
load('measured_data.mat');
Us = Ps./Zs;
Source_data = [Ps ; Us];
                                 % Ps Fuerza Acustica de la Fuente
                                 % Zs Impedancia acustica de la fuente

l  = 1.03 - 0;                   % longitud [m]
De = 35e-3;                      % Diametro Exterior [m]
Di = 25e-3;                      % Diametro Interior [m]
Ri = Di/2;                       % Radio Interior [m]

Tc = 21;                         % Temperatura [°C]
Tk = 273.15 + Tc;                % Temperatura Kelvin
Y  = 1.4;                        % Constante adiabática 
R  = 8.31;                       % Constante de Gas
M  = 29e-3;                      % Masa Molecular del Gas [kg/mol]
c  = sqrt((Y*R*Tk)/(M));         % Velocidad del Sonido
      
ro = 1.2041;                     % Densidad del Medio [kg/m^3]
f  = 1:1:3200;                   % Vector de Frecuencia [Hz]
w  = (2*pi).*f;                  % Vector de Frecuencia Angular [Rad/seg]
k  = w/c;                        % Numero de Onda
Sc = ((Ri^2)*pi);                % Area interior del tubo
Zc = (ro*c)/Sc;                  % Impedancia Acustica 

n = (21*(1.84e-5))/20;                   % Coeficiente de viscosidad                    
alpha = (1/Ri)*(sqrt((w*n)/(2*ro*c^2))); % Coeficiente de atenuación
gama = k-(1i*alpha);                     % Coeficiente modelo disipativo  
                               

% Lossless Pipe 1 Hz<= f =>3200 Hz . Resolución 1Hz

a11 = cos(k*l);
a12 = 1i*Zc*sin(k*l);
a21 = (1i/Zc)*sin(k*l);
a22 = cos(k*l);

b11 = cos(gama*l);
b12 = 1i*Zc*sin(gama*l);
b21 = (1i/Zc)*sin(gama*l);
b22 = cos(gama*l);

ZAM = ((((1/4)*((k*Ri).^2))+(1i*0.6*k*Ri))*(ro*c))/(Sc);

MDP   = zeros(2,2,3200);  % Matriz De Propagacion
P_MDP = zeros(2,2,3200);  % Pseudo Matriz de Propagracion
ZATH  = zeros(1,3200);    % Impedancia Acustica en la Garganta
PTH   = zeros(1,3200);    % Presion en la Gargata
PM    = zeros(1,3200);    % Presion en la Boca
UTH   = zeros(1,3200);    % Velocidad Volumentria en la Garganta

MDPD   = zeros(2,2,3200); % Matriz De Propagacion (Disipativa)
P_MDPD = zeros(2,2,3200); % Pseudo Matriz de Propagracion (Disipativa)
ZATHD  = zeros(1,3200);   % Impedancia Acustica en la Garganta
PTHD   = zeros(1,3200);   % Presion en la Gargata
PMD    = zeros(1,3200);   % Presion en la Boca
UTHD   = zeros(1,3200);   % Velocidad Volumentria en la Garganta

for F = 1:length(f)  
    MDP(:,:,F) = [a11(F) a12(F) ; a21(F) a22(F)];
    P_MDP(:,:,F) = pinv([a11(F) a12(F) ; a21(F) a22(F)]);
    ZATH(F) = ((MDP(1,1,F)*ZAM(F)) + MDP(1,2,F)) / ((MDP(2,1,F)*ZAM(F)) + MDP(2,2,F));
    PTH(F) = Ps(F)*(ZATH(F)/(ZATH(F)+Zs(F)));
    UTH(F) = PTH(F)/ZATH(F);
    PM(F) = (P_MDP(1,1,F)*PTH(F)) + (P_MDP(1,2,F)*UTH(F));
    
    % Modelo Disipativo  
    
    MDPD(:,:,F) = [b11(F) b12(F) ; b21(F) b22(F)];
    P_MDPD(:,:,F) = pinv([b11(F) b12(F) ; b21(F) b22(F)]);
    ZATHD(F) = ((MDPD(1,1,F)*ZAM(F)) + MDPD(1,2,F)) / ((MDPD(2,1,F)*ZAM(F)) + MDPD(2,2,F));
    PTHD(F) = Ps(F)*(ZATHD(F)/(ZATHD(F)+Zs(F)));
    UTHD(F) = PTHD(F)/ZATHD(F);
    PMD(F) = (P_MDPD(1,1,F)*PTHD(F)) + (P_MDPD(1,2,F)*UTHD(F));
end

PM = abs(PM);
PMD = abs(PMD);
PMdB = 20*log10(PM/(20e-6));
PMDdB = 20*log10(PMD/(20e-6));
p_mouthdB = 20*log10(sqrt(p_mouth)/(20e-6)); % p_mouth es el autospectro (magnitud al cuadrado) por ende le saco raiz
difference = PMdB - p_mouthdB;

% Prediccion de radiacion a 0.5 metros Lossless Pipe (Ecu. Piston)

U0 = (PM./(Sc*ZAM));                                           % Velocidad de particula en el extremo abierto del tubo
r = 0.5;                                                       % Distancia fuera del tubo [m]
Pr = ((1i/2).*(ro.*c.*U0).*(Ri./r).*(k.*Ri)).*exp(-1i*(k.*r)); % En estado estacionario desaparecen los terminos dependientes del tiempo
prdB = 20*log10(abs(Pr)/(2e-5));
p_farfielddB = 20*log10(sqrt(p_farfield)/(2e-5));

% Prediccion de radiacion a 0.5 metros Lossly Pipe (Ecu. Piston)

U0D = (PMD./(Sc*ZAM));                                           % Velocidad de particula en el extremo abierto del tubo (Lossly Pipe)                                                   % Distancia fuera del tubo [m]
PrD = ((1i/2).*(ro.*c.*U0D).*(Ri./r).*(k.*Ri)).*exp(-1i*(k.*r));  % En estado estacionario desaparecen los terminos dependientes del tiempo
prDdB = 20*log10(abs(PrD)/(2e-5));

% PLOTS 

figure()

hold on
plot(f,p_mouthdB,'r')
plot(f,PMdB,'b--')
plot(f,difference,'k')
xline(550,'k--');
xline(2880,'k--');

legend('Measured','Predicted','Difference','550 Hz','2880 Hz')
title('Frequency Spectrum in l = 1.03 [m] (Lossless Pipe) ', 'fontname','Times')
ylabel('SPL (dB)','fontname','Times')
xlabel('Frequency (Hz)','fontname','Times')
xlim([0 3200])
ylim([-10 110])
xticks(0:200:3200)
yticks(-10:15:110)
grid on
hold off

% Prediccion de radiacion a 0.5 metros (Lossless Pipe)

figure()

hold on
plot(p_farfielddB,'r')
plot(prdB,'b--')
plot(prdB-p_farfielddB,'k')
xline(550,'k--');
xline(2880,'k--');

legend('Measured','Predicted','Difference','550 Hz','2880 Hz')
title('Frequency Spectrum in l = 1.03 [m] + 0.5 [m] (Lossless Pipe) ', 'fontname','Times')
ylabel('SPL (dB)','fontname','Times')
xlabel('Frequency (Hz)','fontname','Times')
xlim([0 3200])
ylim([-10 80])
xticks(0:200:3200)
yticks(-10:15:80)
grid on
hold off

% Disipativa VS no Disipativa

figure()

hold on
plot(f,PMdB,'b--')
plot(f,PMDdB,'r--')
plot(f,PMdB-PMDdB,'k')
xline(550,'k--');
xline(2880,'k--');

legend('Predicted Lossless Pipe','Predicted Lossly Pipe','Difference','550 Hz','2880 Hz')
title('Frequency Spectrum in l = 1.03 [m] (lossless pipe Vs Lossly Pipe) ', 'fontname','Times')
ylabel('SPL (dB)','fontname','Times')
xlabel('Frequency (Hz)','fontname','Times')
xlim([0 3200])
ylim([-10 110])
xticks(0:200:3200)
yticks(-10:15:110)
grid on
hold off

figure()

hold on
plot(f,p_mouthdB,'r')
plot(f,PMDdB,'b--')
plot(PMDdB-p_mouthdB,'k')
xline(550,'k--');
xline(2880,'k--');

legend('Measured','Predicted Lossly Pipe','Difference','550 Hz','2880 Hz')
title('Frequency Spectrum in l = 1.03 [m] (Lossly Pipe) ', 'fontname','Times','FontSize', 14)
ylabel('SPL (dB)','fontname','Times','FontSize', 13,'fontweight','bold')
xlabel('Frequency (Hz)','fontname','Times','FontSize', 13,'fontweight','bold')
xlim([0 3200])
ylim([-10 110])
xticks(0:200:3200)
yticks(-10:15:110)
grid on
hold off

% Prediccion de radiacion a 0.5 metros (Lossly Pipe)

figure()

hold on
plot(p_farfielddB,'r')
plot(prDdB,'b--')
plot(prDdB-p_farfielddB,'k')
xline(550,'k--');
xline(2880,'k--');

legend('Measured','Predicted','Difference','550 Hz','2880 Hz')
title('Frequency Spectrum in l = 1.03 [m] + 0.5 [m] (Lossly Pipe) ', 'fontname','Times')
ylabel('SPL (dB)','fontname','Times')
xlabel('Frequency (Hz)','fontname','Times')
xlim([0 3200])
ylim([-10 80])
xticks(0:200:3200)
yticks(-10:15:80)
grid on
hold off

%% Metricas de comparación (Intervalo de Cofianza: 550Hz<=f<=2880Hz

% immse(p_mouthdB(550:2880),PMdB(550:2880))
% max(xcorr(p_mouthdB(550:2880),PMdB(550:2880)))

immse(p_farfield,PrD)
immse(p_farfield,Pr)

immse(p_mouth,PMD)
immse(p_mouth,PM)


%%

EMC = zeros(1,3200);
p_mouth2 = sqrt(p_mouth);
for i = 1:1:3200
    EMC(i) = immse(p_mouth2(i),PM(i));
end

plot(f,EMC),axis('tight'),grid on
title('Error Medio Cuadrado por Frecuencia','fontname','Times')
ylabel('Pressure (PA)','fontname','Times')
xlabel('Frequency (Hz)','fontname','Times')
xline(550,'r--');
xline(2880,'r--');
xticks(0:100:3200)
yticks(0:0.1:3.6)
legend('EMC Vs Freq','500 Hz','2880 Hz')

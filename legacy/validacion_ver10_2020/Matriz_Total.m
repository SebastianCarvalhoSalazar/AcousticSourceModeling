% clear;clc;close all;

% Parametros Thiele Small Ejemplo Beranek

% Re  = 4.9;       % [ohms]
% Le  = 50e-6;     % [Micro H]
% Sd  = 0.0007;    % [cm^2]
% Cmc = 0.000141;  % [mm/N]
% Rmc = 0.92;      % [Ns/m]
% Bl  = 3.14;      % [Tm]
% Mms = 0.00032;   % [g]

% Thiele Small Dayton Audio PC68-4 DATASHEET
  
% Re  = 3.8;            % [ohms]
% Le  = 0.29e-3;        % [H]
% Fs  = 117.1;          % [Hz]
% Mms = 1.7e-3;         % [kg]
% Cmc = 1.07e-3;        % [mm/N]
% Rmc = 0.5062;         % [Ns/m]
% Sd  = 0.00212;        % [m^2]
% Bl  = 2.4;            % [Tm]
% Qms = 2.49;
% Qes = 0.87;
% Qts = 0.65;

% Thiele Small Dayton Audio PC68-4 MEDICION 1g
  
% Re  = 4.73;          % [ohms]
% Le  = 0.304e-3;      % [H]
% Fs  = 115.8;         % [Hz]
% Mms = 1.84e-3;       % [kg]
% Cmc = 1.028e-3;      % [mm/N]
% Rmc = 0.467;         % [Ns/m]
% Sd  = 0.00212;       % [m^2]
% Bl  = 2.377;         % [Tm]
% Qms = 2.864;
% Qes = 1.120;
% Qts = 0.805;


% Thiele Small Dayton Audio PC68-4 MEDICION 2g
  
% Re  = 4.73;          % [ohms]
% Le  = 0.304e-3;      % [H]
% Fs  = 115.8;         % [Hz]
% Mms = 1.86e-3;       % [kg]
% Cmc = 1.016e-3;      % [mm/N]
% Rmc = 0.472;         % [Ns/m]
% Sd  = 0.00212;       % [m^2]
% Bl  = 2.391;         % [Tm]
% Qms = 2.864;
% Qes = 1.120;
% Qts = 0.805;

% Thiele Small Dayton Audio PC68-4 MEDICION 3g
  
% Re  = 4.73;          % [ohms]
% Le  = 0.304e-3;      % [H]
% Fs  = 115.8;         % [Hz]
% Mms = 1.9e-3;        % [kg]
% Cmc = 0.992e-3;      % [mm/N]
% Rmc = 0.484;         % [Ns/m]
% Sd  = 0.00212;       % [m^2]
% Bl  = 2.420;         % [Tm]
% Qms = 2.864;
% Qes = 1.120;
% Qts = 0.805;

% Thiele Small Dayton Audio PC68-4 MEDICION 5g
Re = 3.8;
Le  = 0.304e-3;      % [H]
Fs  = 115.8;         % [Hz]
Mms = 2.16e-3;       % [kg]
Cmc = 0.873e-3;      % [mm/N]
Rmc = 0.550;         % [Ns/m]
Sd  = 0.00212;       % [m^2]
Bl  = 2.579;         % [Tm]
Qms = 2.865;
Qes = 1.121;
Qts = 0.806;

% PRUEBAS 

% Re = 3.8;            % [ohms]
% Le  = 0.304e-3;      % [H]
% Fs  = 115.8;         % [Hz]
% Mms = 2.16e-3;       % [kg]
% Cmc = 0.873e-3;      % [mm/N]
% Rmc = 0.550;         % [Ns/m]
% Sd  = 0.00212;       % [m^2]
% Bl  = 2.579;         % [Tm]
% Qms = 2.865;
% Qes = 1.121;
% Qts = 0.806;


% Ecuacion Que relaciona la Velocidad del Sonido con la Temperatura

Tc = 24.6;                       % Temperatura [°C]
Tk = 273.15 + Tc;                % Temperatura Kelvin
Y  = 1.4;                        % Constante adiabática 
R  = 8.31;                       % Constante de Gas
M  = 29e-3;                      % Masa Molecular del Gas [kg/mol]
c  = sqrt((Y*R*Tk)/(M));         % Velocidad del Sonido
ro = 1.2041;                     % Densidad del Medio [kg/m^3]
Zcaracteristica = ro*c;          % Impedancia Caracteristica

% Vectores 

% f = load('PC68-4_dats.txt');                     % DATASHEET VS MODELO
% f  = 20.187:0.3364563:2.000030900000000e+04;       % MEDICIONES REW GUIA DE ONDA 20.7CM/5gr   
f = ZE_LOAD_20CM(60:59444,1)';
w  = (2*pi).*f;                  % Vector de Frecuencia Angular [Rad/seg]
k  = w/c;                        % Numero de Onda

% Hallando Thiele Small Necesarios para el Modelo

% l = 0.207;
l = 0;
Ze = Re + (1i*w*Le);
a = sqrt(Sd/pi);
aT = 0.0325; % Radio del tubo [m] 
ST = 0.0033; % Area del tubo [m^2]
Mmd = Mms - ((16*ro*a^3)/3);  
% Cmc = 1/(((2*pi*Fs)^2)*Mms);  % [mm/N]
% Rmc = (1/Qms)*sqrt(Mms/Cmc);  % [Ns/m]
Zm =  Rmc + (1i*w*Mmd) + (1./(1i*w*Cmc)); %+ 1./(1i*w*(0.0011)); + (Bl^2)./(1200+Re+1i*w*Le);
Zam = (((((1/4)*((k*aT).^2))+(1i*0.61*k*aT))*(ro*c))/(ST)); 
Zs = Zcaracteristica/ST;

% Matrices de Propagacion

n = (21*(1.84e-5))/Tc;                    % Coeficiente de viscosidad                    
alpha = (1/aT)*(sqrt((w*n)/(2*ro*c^2)));  % Coeficiente de atenuación
gama = k -(1i*alpha);                     % Coeficiente modelo disipativo  

A11 = ((Zam.*(Ze.*(Sd^2).*Zs.*cos(gama*l)+(1i*sin(gama*l)).*(Zm.*Ze+(Bl^2))) + Zs.*(1i*Zs.*Ze.*(Sd^2).*sin(gama*l)+cos(gama*l).*(Ze.*Zm+(Bl^2))))./(Zs*Bl*Zam*Sd));
A12 = (1i*Zs.*Ze*(Sd^2).*sin(gama*l)+cos(gama*l).*((Bl^2)+Ze.*Zm))/(Bl*Sd);
A21 = ((Zam.*(Zs.*(Sd^2).*cos(gama*l)+1i.*Zm.*sin(gama*l)) + Zs.*(1i*Zs.*(Sd^2).*sin(gama*l)+Zm.*cos(gama*l)))./(Zs*Bl*Sd*Zam));
A22 = (1i*Zs*(Sd^2).*sin(gama*l)+Zm.*cos(gama*l))/(Bl*Sd);

V = 0.35*ones(1,length(f)); 
I = zeros(1,length(f));
ZE = zeros(1,length(f));

Phase_ZE = zeros(1,length(f));
MDP = zeros(2,2,length(f));
P_MDPTS = zeros(2,2,3200);
PZAM = zeros(1,length(f));
Phase_PZAM = zeros(1,length(f));

tic
for F = 1:length(f)
    ZE(F) = A11(F)/A21(F);
    Phase_ZE(F) = atan(imag(ZE(F))/real(ZE(F)));
    
    I(F) = V(F)/(ZE(F));
    P_MDPTS(:,:,F) = pinv([A11(F) A12(F) ; A21(F) A22(F)]);
    PZAM(F)= ((P_MDPTS(1,1,F).*V(F))+(P_MDPTS(1,2,F)*I(F)));
    Phase_PZAM(F) = atan(imag(PZAM(F))/real(PZAM(F)));
end
toc

% COMPORBANDO Eg/A11 = PM 
PM = V./A11;
PMdB = 20*log10(abs(PM)/20e-6);
Phase_PM = zeros(1,length(f));
for F = 1:length(f)
  Phase_PM(F) = atan(imag(PM(F))/real(PM(F)));
end

% PLOTS

figure()
subplot(211)
semilogx(f,abs(ZE))
title('Phase and Magnitude Diagram (Dayton Audio PC68-4)','Fontname','Times','FontSize', 14)
ylabel('Electrical Impedance (\Omega)','Fontname','Times','FontSize', 13,'fontweight','bold')
% ylim([0 16]), yticks(0:2:16)
legend('|ZE|'),grid on

subplot(212)
semilogx(f,(Phase_ZE*180)/pi,'r')
xlabel('Frequency (Hz)','Fontname','Times','FontSize', 13,'fontweight','bold')
ylabel('Phase (deg)','Fontname','Times','FontSize', 13,'fontweight','bold')
% ylim([-1 1]), yticks(-0.8:0.2:0.8)
legend('Phase'),grid on

PZAMdB = 20*log10(abs(PZAM)/(20e-6));

figure()
subplot(211)
hold on
semilogx(f,PZAMdB,'b')
semilogx(f,20*log10(abs(V./A11)/(20e-6)),'k--')
title('Phase and Magnitude Diagram (Dayton Audio PC68-4)','Fontname','Times','FontSize', 14)
ylabel(' SPL (dB) ','Fontname','Times','FontSize', 13,'fontweight','bold')
legend('Mouth Pressure with inverse matrix','Mouth Pressure with eg/a11')
axis('tight'),grid on
hold off


subplot(212)
hold on
semilogx(f,(Phase_PZAM*180)/pi,'r')
semilogx(f,(Phase_PM*180)/pi,'k--')
xlabel('Frequency (Hz)','Fontname','Times','FontSize', 13,'fontweight','bold')
ylabel('Phase (deg)','Fontname','Times','FontSize', 13,'fontweight','bold')
legend('Phase with inverse matrix','Phase with atan(imag(eg/a11)/real(eg/a11))'),grid on
axis('tight'),grid on
hold off

figure()

subplot(411)
semilogx(f,real(V),'b')
legend('Voltage')
axis('tight'),grid on

subplot(412)
semilogx(f,real(I),'r')
legend('Current')
axis('tight'),grid on

subplot(413)
semilogx(f,real(ZE),'k')
legend('Impedance')
axis('tight'),grid on

subplot(414)
semilogx(f,real(I.*V),'g')
legend('power')
axis('tight'),grid on

%% Prediccion de radiacion a 0.5 metros Lossly Pipe (Ecu. Piston)


r = 0.5 ;                                                       % Distancia fuera del tubo [m]
U0 = (PZAM./(Sd*Zam));                                         % Velocidad de particula en el extremo abierto del tubo (Lossly Pipe)                                                   % Distancia fuera del tubo [m]
Pr = ((1i/2).*(ro.*c.*U0).*(a./r).*(k.*a)).*exp(-1i*(k.*r));   % En estado estacionario desaparecen los terminos dependientes del tiempo
PrdB = 20*log10(abs(Pr)/(20e-6));

subplot(211)
semilogx(f,PrdB,'b')
title(['Frequency Spectrum - Farfield Pressure in r = ', num2str(r)],'fontname','Times')
ylabel('SPL (dB)','fontname','Times')
grid on,axis('tight'),legend('Farfield')

subplot(212)
semilogx(f,PZAMdB,'r')
ylabel('SPL (dB)','fontname','Times')
xlabel('Frequency (Hz)','fontname','Times')
grid on,axis('tight'),legend('PZAM')

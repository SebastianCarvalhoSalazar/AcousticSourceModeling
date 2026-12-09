clear;clc;close all;

% Thiele Small Dayton Audio PC68-4 DATASHEET
  
% Re  = 6.6;            % [ohms]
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
  
Re  = 4.74;          % [ohms]
Le  = 0.304e-3;      % [H]
Fs  = 115.8;         % [Hz]
Mms = 2.16e-3;        % [kg]
Cmc = 0.873e-3;      % [mm/N]
Rmc = 0.550;         % [Ns/m]
Sd  = 0.00212;       % [m^2]
Bl  = 2.579;         % [Tm]
Qms = 2.865;
Qes = 1.121;
Qts = 0.806;

% Ecuacion Que relaciona la Velocidad del Sonido con la Temperatura

Tc = 24.6;                         % Temperatura [°C]
Tk = 273.15 + Tc;                % Temperatura Kelvin
Y  = 1.4;                        % Constante adiabática 
R  = 8.31;                       % Constante de Gas
M  = 29e-3;                      % Masa Molecular del Gas [kg/mol]
c  = sqrt((Y*R*Tk)/(M));         % Velocidad del Sonido
ro = 1.2041;                     % Densidad del Medio [kg/m^3]
Zcaracteristica = ro*c;          % Impedancia Caracteristica

% Vectores 

f  = 20.187:0.3364563:3062.4;    % Vector de Frecuencia [Hz]
w  = (2*pi).*f;                  % Vector de Frecuencia Angular [Rad/seg]
k  = w/c;                        % Numero de Onda

% Hallando Thiele Small Necesarios para el Modelo

l = 0.1:0.1:1;
% l = 0;
Ze = Re + (1i*w*Le);
a = sqrt(Sd/pi);
aT = 0.0325; % Radio del tubo [m]
ST = 0.0033; % Area del tubo [m^2]
Mmd = Mms - ((16*ro*a^3)/3);  
% Cmc = 1/(((2*pi*Fs)^2)*Mms);  % [mm/N]
% Rmc = (1/Qms)*sqrt(Mms/Cmc);  % [Ns/m]
Zm = Rmc + (1i*w*Mmd) + (1./(1i*w*Cmc)); %+ (1./(1i*w*4.871));
% Zam = (1/2)*(((((1/4)*((k*aT).^2))+(1i*0.6*k*aT))*(ro*c))/(ST)); % Radiando al aire libre
Zam = (((((1/4)*((k*aT).^2))+(1i*0.6*k*aT))*(ro*c))/(ST)); % Acoplada al tubo
Zs = Zcaracteristica/ST;

% Matrices de Propagacion

n = (21*(1.84e-5))/20;                    % Coeficiente de viscosidad                    
alpha = (1/a)*(sqrt((w*n)/(2*ro*c^2)));   % Coeficiente de atenuación
gama = k -(1i*alpha);                     % Coeficiente modelo disipativo  

V = 5*ones(1,length(f)); 
I = zeros(1,length(f));
ZE = zeros(length(l),length(f));
Phase_ZE = zeros(length(l),length(f));

A11 = zeros(length(l),length(f));
A12 = zeros(length(l),length(f));
A21 = zeros(length(l),length(f));
A22 = zeros(length(l),length(f));

P_MDPTS    = zeros(2,2,length(f));
PZAM       = zeros(length(l),length(f));
Phase_PZAM = zeros(length(l),length(f));

tic
for L = 1:length(l)
    A11(L,:) = (Zam.*(Ze.*(Sd^2).*Zs.*cos(gama.*l(L))+(1i*sin(gama.*l(L))).*(Zm.*Ze+(Bl^2))) + Zs.*(1i*Zs.*Ze.*(Sd^2).*sin(gama.*l(L))+cos(gama.*l(L)).*(Ze.*Zm+(Bl^2))))./(Zs*Bl*Zam*Sd);     A12(L,:) = (1i*Zs.*Ze*(Sd^2).*sin(gama.*l(L))+cos(gama.*l(L)).*((Bl^2)+Ze.*Zm))/(Bl*Sd);
    A21(L,:) = (Zam.*(Zs.*(Sd^2).*cos(gama.*l(L))+1i.*Zm.*sin(gama.*l(L))) + Zs.*(1i*Zs.*(Sd^2).*sin(gama.*l(L))+Zm.*cos(gama.*l(L))))./(Zs*Bl*Sd*Zam);
    A22(L,:) = (1i*Zs*(Sd^2).*sin(gama.*l(L))+Zm.*cos(gama.*l(L)))/(Bl*Sd);
    ZE(L,:) = A11(L,:)./A21(L,:);
    Phase_ZE(L,:) = atan(imag(ZE(L,:))./real(ZE(L,:)));
    I(L,:) = V./(ZE(L,:));
    
    for F = 1:length(f)
        P_MDPTS(:,:,F) = pinv([A11(L,F) A12(L,F) ; A21(L,F) A22(L,F)]);
        PZAM(L,F)= ((P_MDPTS(1,1,F).*V(F))+(P_MDPTS(1,2,F)*I(L,F)));
        Phase_PZAM(L,F) = atan(imag(PZAM(L,F))/real(PZAM(L,F)));
    end
end
toc

mesh(20*log10(abs(PZAM)/(20e-6)))
xlabel('Frequency (Hz)')
zlabel('SPL (dB)')
ylabel('tube length (m)')
% yticks([1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21])
% yticklabels({'0','0.01','0.02','0.03','0.04','0.05','0.06','0.07','0.08','0.09','0.10','0.11','0.12','0.13','0.14','0.15','0.16','0.17','0.18','0.19','0.20'})
% yticks([1 2 3 4 5 6 7 8 9])
% yticklabels({'0','0.025','0.05','0.075','0.1','0.125','0.150','0.175','0.2'})
yticks([1 2 3 4 5 6 7 8 9 10])
yticklabels({'0.1','0.2','0.3','0.4','0.5','0.6','0.7','0.8','0.9','1'})
title('SPL in the Mouth of the Transmission line with 5 volts in the Input (Dayton Audio PC68-8-1/2)')
grid on, axis('tight'),colorbar,colormap jet,caxis ([110 147])

% mesh(abs(ZE)),grid on,axis('tight'),colorbar,colormap jet
% mesh((Phase_ZE*180)/pi),grid on,axis('tight'),colorbar,colormap jet
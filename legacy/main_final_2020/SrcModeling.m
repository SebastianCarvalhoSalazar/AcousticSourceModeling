function [f,df,ZE,Phase_ZE,V,I,WE,Phase_WE,PZAMdB,Phase_PZAM,WA,Phase_WA,Efficiency,Phase_Efficiency,U0,V_U0,X_U0V,ka...
    ,OCTAVAS,fmin,fmax,Zcaracteristica,a,k,Pref,PZAM_1m_dB,Phase_PZAM_1m] = SrcModeling(N,Bl,Re,Le,Mms,Cmc,Rmc,Sd,l,Vg)
close all;

% Este código calcula la Impedancia Electrica, Presion, Velocidad Volumetrica
% y de particula de N  pistones empotrados en una pared infinita acoplados o no 
% a una linea de transmision a partir de sus Parametros Thiele Small.

% Sebastian Carvalho Salazar, Felipe Carvajal y Sebastian Lopez Mejia.
% Abril 12, 2020

% OCTAVAS

OCTAVAS = [31.5 63 125 250 500 1000 2000 4000 8000 16000];  % Octavas
fmin = round(OCTAVAS./sqrt(2));                             % Frecuencia inferior octavas
fmax = round(OCTAVAS.*sqrt(2));                             % Frecuencia superior octavas

% Ecuacion Que relaciona la Velocidad del Sonido con la Temperatura

Tc = 21.8255;                    % Temperatura [°C]
Tk = 273.15 + Tc;                % Temperatura Kelvin
Y  = 1.4;                        % Constante adiabática 
R  = 8.31;                       % Constante de Gas
M  = 29e-3;                      % Masa Molecular del Gas [kg/mol]
c  = sqrt((Y*R*Tk)/(M));         % Velocidad del Sonido
ro = 1.2041;                     % Densidad del Medio [kg/m^3]
Zcaracteristica = ro*c;          % Impedancia Caracteristica

% Creando vecores 

df = 1;                          % Periodo de Muestreo
f = min(fmin):df:max(fmax);      % Vector de frecuencias [HZ]  
w  = (2*pi).*f;                  % Vector de Frecuencia Angular [Rad/seg]
w = repmat(w,[N,1]);             % Matriz de frecuencia angular
k  = w./c;                       % Numero de Onda

% Caracteristicas del Sistema

Ze = Re + (1i.*w.*Le);                                      % Impedancia electrica 
a = sqrt(Sd/pi);                                            % Radio del Altavoz [m]
ka = k.*a;                                                  % Radio del Piston x Numero de onda
aT = 0.022;                                                 % Radio del tubo [m] 
ST = pi*(aT^2);                                             % Area del tubo [m^2]
Mmd = Mms - ((16*ro*a.^3)/3);                               % Extraer la masa de aire que se acopla al diafragma
Zm =  Rmc + (1i.*w.*Mmd) + (1./(1i.*w.*Cmc));               % Impedancia Mecanica Total
Zam = (((((1/4)*((k*aT).^2))+(1i*0.61*k*aT))*(ro*c))/(ST)); % CONDICION DE FRONTERA
Zs = Zcaracteristica/ST;                                    % Impedancia caracteristica en una superficie determinada

% Matrices de Propagacion

n = (21*(1.84e-5))/Tc;                    % Coeficiente de viscosidad                    
alpha = (1/aT)*(sqrt((w*n)/(2*ro*c^2)));  % Coeficiente de atenuación
gama = k -(1i*alpha);                     % Coeficiente modelo disipativo 

% Coeficientes de Propagacion

A11 = ((Zam.*(Ze.*(Sd.^2).*Zs.*cos(gama*l) +(1i*sin(gama*l)).*(Zm.*Ze+(Bl.^2))) + Zs.*(1i*Zs.*Ze.*(Sd.^2).*sin(gama*l)+cos(gama*l).*(Ze.*Zm+(Bl.^2))))./(Zs.*Bl.*Zam.*Sd));
% A12 = (1i*Zs.*Ze.*(Sd.^2).*sin(gama*l)+cos(gama*l).*((Bl.^2)+Ze.*Zm))./(Bl.*Sd);
A21 = ((Zam.*(Zs.*(Sd.^2).*cos(gama*l)+1i.*Zm.*sin(gama*l)) + Zs.*(1i*Zs.*(Sd.^2).*sin(gama*l)+Zm.*cos(gama*l)))./(Zs.*Bl.*Sd.*Zam));
% A22 = (1i*Zs*(Sd.^2).*sin(gama*l)+Zm.*cos(gama*l))./(Bl.*Sd);

% SOURCE PARAMETERS

Pref = 20e-6;                                       % Presion de Referencia
V = Vg*ones(1,length(f));                           % Vector de voltaje constante
ZE = A11./A21;                                      % IMPEDANCIA ELECTRICA 
Phase_ZE = (atan(imag(ZE)./real(ZE))*180)/pi;       % FASE DE LA IMPEDANCIA ELECTRICA [Deg]
I = V./ZE;                                          % Corriente 
WE = I.*V;                                          % Potencia Electrica
Phase_WE = (atan(imag(WE)./real(WE))*180)/pi ;      % Fase de la potencia Electrica [Deg]

PZAM = V./A11;                                      % Precion en la Boca de la Linea de Transmicion
PZAMdB = 20*log10(abs(PZAM)/Pref);                  % Precion en la Boca de la Linea de Transmicion en dB
Phase_PZAM = (atan(imag(PZAM)./real(PZAM))*180)/pi; % Fase de la Precion en la Boca de la Linea de Transmicion [Deg]
U0 = (PZAM./(Sd.*Zam));                             % Velocidad de particula en el extremo abierto del tubo (Lossly Pipe) 
V_U0 = (PZAM./Zam);                                 % Velocidad Volumentrica en el extremo abierto del tubo (Lossly Pipe) 
WA = PZAM.*V_U0;                                      % Potencia Acustica
Phase_WA = (atan(imag(WA)./real(WA))*180)/pi;       % Fase de la Potencia Acustica 
Efficiency = WA./WE;                                % Relacion entre Potencia Electrica y Potencia Acustica 
Phase_Efficiency = (atan(imag(Efficiency)./...
    real(Efficiency))*180)/pi;                      % Fase de la Eficiencia 
X_U0V = U0./(1i*w(1,:));                            % Desplazamiento del diafragma

r = 1; % Distancia en metros
PZAM_1m = ((1i/2).*(ro.*c.*U0).*(a./r).*(k.*a)).*exp(-1i*(k.*r));
PZAM_1m_dB = 20*log10(abs(PZAM_1m)./Pref);
% Phase_PZAM_1m = rad2deg(atan(imag(PZAM_1m)./real(PZAM_1m)));
% Phase_PZAM_1m = unwrap(angle(PZAM_1m),[],2);
Phase_PZAM_1m = rad2deg(unwrap(atan2(imag(PZAM_1m),real(PZAM_1m))));

% EffMax = (100.*Bl.^2)./(sqrt((Bl.^2)+Sd.*Zcaracteristica.*Re)+sqrt(Sd.*Zcaracteristica.*Re)).^2;
end


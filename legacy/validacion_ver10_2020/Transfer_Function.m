% Thiele Small Dayton Audio PC68-4 (Medición 5g)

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

% Ecuacion Que relaciona la Velocidad del Sonido con la Temperatura

Tc = 24.6;                       % Temperatura [°C]
Tk = 273.15 + Tc;                % Temperatura Kelvin
Y  = 1.4;                        % Constante adiabática 
R  = 8.31;                       % Constante de Gas
M  = 29e-3;                      % Masa Molecular del Gas [kg/mol]
c  = sqrt((Y*R*Tk)/(M));         % Velocidad del Sonido
ro = 1.2041;                     % Densidad del Medio [kg/m^3]
Zcaracteristica = ro*c;          % Impedancia Caracteristica

% Creando vecores 
Fm = 1;                        % Frecuencia de Muestreo
dt = 1/Fm;                     % Periodo de Muestreo
f = 1:dt:20000;                 % Vector de frecuencias [HZ]  
w  = (2*pi).*f;                % Vector de Frecuencia Angular [Rad/seg]
k  = w/c;                      % Numero de Onda

% Caracteristicas del Sistema

l = 0;                                                      % Longitud del Tubo [m]
Ze = Re + (1i*w*Le);                                        % Impedancia electrica 
a = sqrt(Sd/pi);                                            % Radio del Altavoz [m]
aT = 0.0325;                                                % Radio del tubo [m] 
ST = 0.0033;                                                % Area del tubo [m^2]
Mmd = Mms - ((16*ro*a^3)/3);                                % Extraer la masa de aire que se acopla al diafragma
Zm =  Rmc + (1i*w*Mmd) + (1./(1i*w*Cmc));                   % Impedancia Mecanica Total
Zam = (((((1/4)*((k*aT).^2))+(1i*0.61*k*aT))*(ro*c))/(ST)); % CONDICION DE FRONTERA
Zs = Zcaracteristica/ST;                                    % Impedancia caracteristica en una superficie determinada


s = 1i*w;
eg = 1;
Rg = 1100;
TF = ((eg*Bl)/((Mms*(Rg+Re)))*(s./((s.^2) + (s.*(Zm/Mms)) + (115.8*2*pi))));
IRP = atan(imag(TF)./real(TF));


subplot(411)
plot(f,abs(TF)),grid on,axis('tight'),xlim([20.187 1000])
legend('Magnitude')
subplot(412)
plot(f,IRP,'r'),grid on,axis('tight'),xlim([20.187 1000])
legend('Phase')
subplot(413)
plot(f,real(TF)),grid on,axis('tight'),xlim([20.187 1000])
legend('Real')
subplot(414)
plot(f,imag(TF),'r'),grid on,axis('tight'),xlim([20.187 1000])
legend('Imag')




function [THETA,theta,P,Source_Radiation_dB_T,DI,DI_NSRC,Frequency_Response,Phase_Frequency_Response,Frequency_Response_NSRC,OCT_dB...
    ,P_OCT_NSRC_dB,theta_idx]...
    = DirectivityPattern(N,dist_src,OCTAVAS,fmin,fmax,f,df,U0,Zcaracteristica,ka,a,k,Pref)
close all;
% Este código calcula el patron de directividad  por octavas de N pinstones
% empotrados en pantalla infinita a partir de la U0(Velocidad de particula) 
% estimada en Source_Modeling_with_Thiele_Small_Parameters.m, la sintesis 
% de sus patrones de directiviad, Su indice de directividad y su respuesta 
% en frecuencia total y por octavas a 0[°] y r[m]

% Sebastian Carvalho Salazar, Felipe Carvajal y Sebastian Lopez Mejia.
% Abril 12, 2020

H_dir = @(nu) 2*besselj(1,nu)./nu;  % función de directividad
r = 1;                              % distancia al observador (m)
d_theta = pi/180;                   % Diferencial de theta
theta = pi/2:-d_theta:-pi/2;        % Vector que representa el dominio polar (Semiesfera - Radiacion Frontal)
theta(isnan(theta)) = eps;          % Asignar a valores NaN el valor minimo capas de generar MATLAB
theta(theta == 0) = eps;            % Asignar a valores 0 el valor minimo capas de generar MATLAB
  
p = zeros(length(f),length(theta),N); % Patron de directividad de cada fuente
P = zeros(length(f),length(theta));   % Sintesis del campo radiado por las fuentes 
Q = zeros(1,length(f));               % indice de directividad
theta_disp = 0;                       % Theta en el que se quiere tomar la respuesta en frecuencia
[~ , theta_idx] = min(abs(theta_disp - theta)); % Triangular theta

OCT = zeros(length(OCTAVAS),N);                         % Presion en 0° por octavas[dB]     
P_OCT = zeros(length(OCTAVAS),length(theta),N);         % Patron de directividad por bandas de octava [dB]
KA_OCT = zeros(length(OCTAVAS),N);                      % promedio de todos los KA que componen cada octava
THETA = zeros(N,length(theta));                         % Vector de agulos de cada fuente
OCT_NSRC = zeros(length(OCTAVAS),1);                    % Presion en octavas de la sintesis de N fuentes      
P_OCT_NSRC = zeros(length(OCTAVAS),length(theta));      % Patron de directividad por bandas de octava de la sintesis de N fuentes [PA]
Frequency_Response = zeros(N,length(f));                % Respuesta en frecuencia a 0° y 1m
Phase_Frequency_Response = zeros(N,length(f));          % Fase de la Respuesta en frecuencia

x = r.*sin(theta); % Cordenada Carteciana x
y = r.*cos(theta); % Cordenada Carteciana y
lentgh_array = (N)*dist_src; % Longitud del arreglo
src(1:N,1) = (((-lentgh_array+dist_src)/2) : dist_src : (lentgh_array/2)); % Cordenadas del arreglo para X ya que Y es constante

for N_SRC = 1:N
    
    for F = 1:df:length(f)
        
        x_src = x - src(N_SRC);
        y_src = y - 0;
       
        r = sqrt(x_src.^2+y_src.^2);
        theta = atan(x_src./y_src);
        theta(isnan(theta)) = eps;
        theta(theta==0) = eps;
        
        p(F,:,N_SRC) = U0(N_SRC,F).*(1j/2)*Zcaracteristica.*a(N_SRC,1).*ka(N_SRC,F).*...
                         H_dir(ka(N_SRC,F).*sin(theta)).*...
                            exp(-1j*k(N_SRC,F).*r)./r;  
                        
        Q(N_SRC,F) = (abs(p(F,theta_idx,N_SRC))^2) / (mean(abs(p(F,:,N_SRC)).^2));    
    
    end
    
    THETA(N_SRC,:) = theta;
    P = P + p(:,:,N_SRC);
    Frequency_Response(N_SRC,:) = 20.*log10(abs(p(:,theta_idx,N_SRC))./Pref);
    Phase_Frequency_Response(N_SRC,:) = rad2deg(unwrap(atan2(imag(p(:,theta_idx,N_SRC)),real(p(:,theta_idx,N_SRC))),[],2));
    
    for i = 1:length(OCTAVAS)
        if   fmin(i) <= f(1,:) <= fmax(i)
            [~ , fmax_idx] = min(abs(fmax(i) - f));
            [~ , fmin_idx] = min(abs(fmin(i) - f));
            OCT(i,N_SRC) = mean(abs(p(fmin_idx:fmax_idx,theta_idx,N_SRC))); 
            P_OCT(i,:,N_SRC) = mean(abs(p(fmin_idx:fmax_idx,:,N_SRC)));
            KA_OCT(i,N_SRC) = mean(ka(N_SRC,fmin_idx:fmax_idx));
            
            OCT_NSRC(i) = mean(abs(P(fmin_idx:fmax_idx,theta_idx)));
            P_OCT_NSRC(i,:) = mean(abs(P(fmin_idx:fmax_idx,:)));
        end
        
    end
    
end

DI = 10.*log10(Q);                                                   % Indice de directividad de cada fuente
OCT_NSRC_dB = 20*log10(OCT_NSRC./Pref);                              % Presion en octavas de la sintesis de N fuentes                     
OCT_dB = 20.*log10(OCT./Pref);                                       % Presion en 0° por octavas[dB]
% P_OCT_dB = 20.*log10(P_OCT./Pref);                                 % Patron de directividad por bandas de octava [dB]
P_OCT_NSRC_dB = 20.*log10(P_OCT_NSRC./Pref);                         % Patron de directividad por bandas de octava de la sintesis de N fuentes [dB]
OCT_dB = [OCT_dB OCT_NSRC_dB];                                       % Une los SPL por octavas de cada fuente con el total 
% Source_Radiation_dB = 20.*log10(abs(p)./Pref);                     % Presion de todas las fuentes [dB]
Frequency_Response_NSRC = 20.*log10(abs(P(:,theta_idx))./Pref);      % Presion en 0° para todas las frecuencias de la Sintesis de N fuentes
DI_NSRC = 10.*log10((abs(P(:,theta_idx)).^2)./mean(abs(P).^2,2));    % Indice de directividad de la sintesis de N fuentes
Source_Radiation_dB_T = 20.*log10(abs(P)./Pref);                     % Patron de directividad por frecuencia de cada fuente

end


clear;close all;clc;
tic
% TS_VAR: 
%        1: Fuentes Iguales
%        2: Variando todos los Ts
%        3: Variando Bl
%        4: Variando Re
%        5: Variando Mms
%        6: Variando Cmc
%        7: Variando Rmc

% TS_VAR                % Parametro Thiele Small Que desea Variar

N    = 10;              % Número de pistones
NN   = 1:N;             % Vector de Pistones
NumIter = 4;            % Numero de veces que desea iterar el codigo

Blb  = 1.93;            % Campo Magnetico           - [Tm]
Reb  = 3.4;             % Resistencia Electrica DC  - [Ohms]
Leb  = 0.02e-3;         % Inductancia Electrica     - [mH]
Mmsb = 0.0014;          % Masa Mecanica             - [kg]
Cmcb = 0.9077e-3;       % Compiancia Mecanica       - [mm/N]
Rmcb = 0.4282;          % Resistencia Mecanica      - [Ns/m]
Sdb  = 0.00152;         % Superficie del Diafragma  - [m^2]

l = 0.207;              % Longitud Waveguide    - [m]
Vg = 2.83;              % Voltage del generador     - [V]
dist_src = 0.089;       % Distancia entre fuentes   - [m]

res = 0.05;             % Resolucion del dominio    - [m]
dim_dom = [6,6,3];      % Dimensiones del dominio   - [m]
src_0   = [3,0,1.5];    % Ubicación del piston      - [m]

a1 = sqrt(Sdb/pi);      % Radio del piston
c = 344;                % Velocidad del sonido

f_disp = [200 300 424 430 500 800 1000 1174 1185 1200 1962 2000 2500 2745 3000 3342 3530 3865 4000]; % Frecuencias que se desan analizar [Hz]
CDist = (((a1^2)*f_disp./c)-(c./(4*f_disp))); % Distancia critica en que no converge la ecu del piston

FrequencyResponsesTs = zeros(7,22606);              % Apila la respuesta en frecuencia al variar cada Ts
AllFrequencyResponsesTs = zeros(7,22606,NumIter);   % Apila FrequencyResponsesTs de cada interacion
DI_NSRC_Ts = zeros(7,22606);                        % Apila el indice de directividad al variar cada Ts
All_DI_NSRC = zeros(7,22606,NumIter);               % Apila DI_NSRC_Ts de cada interacion 
CCNS = 0:(7*NumIter - 1);
pconta = 1;

for ITER = 1:NumIter
    
    for TS_VAR = 1:7

        % Variabilidad de los parametros Thiele Small
        [Bl,Re,Le,Mms,Cmc,Rmc,Sd,Fs] = TSD(TS_VAR,N,Blb,Reb,Leb,Mmsb,Cmcb,Rmcb,Sdb);
        Bl(1) = Blb; Re(1) = Reb; Mms(1) = Mmsb; Cmc(1) = Cmcb; Rmc(1) = Rmcb;
               
%         % Parametros de la fuente
        [f,df,ZE,Phase_ZE,V,I,WE,Phase_WE,PZAMdB,Phase_PZAM,WA,Phase_WA,Efficiency...
            ,Phase_Efficiency,U0,V_U0,X_U0V,ka,OCTAVAS,fmin,fmax,Zcaracteristica,a,k,Pref,...
            PZAM_1m_dB,Phase_PZAM_1m]...
            = SrcModeling(N,Bl,Re,Le,Mms,Cmc,Rmc,Sd,l,Vg);
         
%          Sources synthesis
        [N_Sourses_Radiation_dB,X,Y,src,kd,FIDX] = SrcSynthesis(f,f_disp,res,dist_src,k,dim_dom,src_0,N,U0...
            ,Zcaracteristica,a,ka,Pref);
        
%         Patron de directividad, indice de directividad y Respuesta en Frecuencia.
        [THETA,theta,P,Source_Radiation_dB_T,DI,DI_NSRC,Frequency_Response,Phase_Frequency_Response,Frequency_Response_NSRC...
            ,OCT_dB,P_OCT_NSRC_dB,theta_idx] = DirectivityPattern(N,dist_src,OCTAVAS,fmin,fmax,f...
            ,df,U0,Zcaracteristica,ka,a,k,Pref);
        
%          Plots 1
        PLT1(ITER,TS_VAR,Bl,Re,Le,Mms,Cmc,Rmc,Sd,Fs,f,NN,ZE,Phase_ZE,V,I,WE,Phase_WE,PZAMdB...
            ,Phase_PZAM,WA,Phase_WA,Efficiency,Phase_Efficiency,U0,V_U0,X_U0V,ka,PZAM_1m_dB,Phase_PZAM_1m...
            ,theta_idx,theta)

%          Plots 2
        PLT2(ITER,TS_VAR,f,N,NN,THETA,theta,P,Source_Radiation_dB_T,DI,DI_NSRC,Frequency_Response...
            ,Phase_Frequency_Response,Frequency_Response_NSRC,OCT_dB,P_OCT_NSRC_dB,dist_src,theta_idx,OCTAVAS)
        
%          Plots 2.1
        PLT2_1(ITER,TS_VAR,f,dist_src,N,THETA,theta,P_OCT_NSRC_dB,Source_Radiation_dB_T,FIDX)
        
%          Plots 3
        PLT3(CDist,ITER,TS_VAR,f,X,Y,N_Sourses_Radiation_dB,ka,src,kd,FIDX)
        
%          Plot 3.1
        PLT3_1(CDist,ITER,TS_VAR,f,X,Y,N_Sourses_Radiation_dB,ka,kd,FIDX)
        
%         Almacenando Resultados
        FrequencyResponsesTs(TS_VAR,:) = Frequency_Response_NSRC;
        DI_NSRC_Ts(TS_VAR,:) = DI_NSRC;
        AllN_Sourses_Radiation_dB(:,:,(length(f_disp)*pconta)-(length(f_disp)-1):length(f_disp)*pconta)=N_Sourses_Radiation_dB;
        All_Source_Radiation(:,:,pconta)=Source_Radiation_dB_T;
        All_directivity(:,:,pconta) = Source_Radiation_dB_T;
        
pconta = pconta+1;

    end
    
    AllFrequencyResponsesTs(:,:,ITER) = FrequencyResponsesTs;
    All_DI_NSRC(:,:,ITER) =  DI_NSRC_Ts;
   
end

%%

% Comparación de Resultados
FrequencyResponseComparison(f,NumIter,AllFrequencyResponsesTs,dist_src)
DirectivityIndexComparison(f,NumIter,All_DI_NSRC,dist_src)
SrcSynthesisComparison(N,Sdb,f_disp,FIDX,f,X,Y,ka,src,THETA,kd,NumIter,AllN_Sourses_Radiation_dB,All_Source_Radiation,dist_src)
DirectivityPattern_Comparison(f_disp,FIDX,NumIter,All_directivity)
close all;
toc

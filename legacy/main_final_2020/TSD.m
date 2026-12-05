function [Bl,Re,Le,Mms,Cmc,Rmc,Sd,Fs] = TSD(TS_VAR,N,Blb,Reb,Leb,Mmsb,Cmcb,Rmcb,Sdb)
close all;

% TSD  : Thiele Small Distribution.
% Bla  : Desviacion stnd
% Rea  : Desviacion stnd
% Mmsa : Desviacion stnd
% Cmca : Desviacion stnd
% Rmca : Desviacion stnd
% TS_VAR: 
%        1: Fuentes Iguales
%        2: Variando todos los Ts
%        3: Variando Bl
%        4: Variando Re
%        5: Variando Mms
%        6: Variando Cmc
%        7: Variando Rmc

if TS_VAR == 1
    
    Bla =  0;           
    Rea =  0;            
    Mmsa = 0;           
    Cmca = 0;            
    Rmca = 0;            
    
elseif TS_VAR == 2
    
    Bla = Blb*0.306;     
    Rea = Reb*0.0073;    
    Mmsa = Mmsb*0.0512;  
    Cmca = Cmcb*0.0757;  
    Rmca = Rmcb*0.0747;  
    
elseif TS_VAR == 3
    
    Bla = Blb*0.306;     
    Rea =  0;            
    Mmsa = 0;            
    Cmca = 0;            
    Rmca = 0;           
    
elseif TS_VAR == 4
    
    Bla =  0;           
    Rea = Reb*0.0073;    
    Mmsa = 0;         
    Cmca = 0;         
    Rmca = 0;       
    
elseif TS_VAR == 5
    
    Bla =  0;           
    Rea =  0;    
    Mmsa = Mmsb*0.0512;         
    Cmca = 0;         
    Rmca = 0;    
    
elseif TS_VAR == 6
    
    Bla =  0;           
    Rea =  0;    
    Mmsa = 0;         
    Cmca = Cmcb*0.0757;   
    Rmca = 0;    
    
elseif TS_VAR == 7
    
    Bla =  0;           
    Rea =  0;    
    Mmsa = 0;         
    Cmca = 0;   
    Rmca = Rmcb*0.0747;    

else
        
    disp('      - ACABA DE EXCEDER EL NÚMERO DE PARÁMETROS: SE ASUMIRÁN FUENTES IGUALES.     ')
    
    Bla  = 0;
    Rea  = 0;
    Mmsa = 0;
    Cmca = 0;
    Rmca = 0;
    
end

Bl = Bla.*randn(N,1) + Blb;     % [Tm] para no variar cambiar Bla por 0

Re =  Rea.*randn(N,1) + Reb;    % [Ohms] para no vari ar cambiar Rea por 0

Mms  = Mmsa.*randn(N,1) + Mmsb; % [kg] para no variar cambiar Mmsa por 0

Cmc = Cmca.*randn(N,1) + Cmcb;  % [mm/N] para no variar cambiar Cmca por 0

Rmc = Rmca.*randn(N,1) + Rmcb;  % [Ns/m] para no variar cambiar Rmca por 0

Le  = Leb*ones(N,1);            % [mH]

Sd  = Sdb*ones(N,1);            % [m^2]

Fs = 1./(2*pi*sqrt(Cmc.*Mms));  % [Hz]







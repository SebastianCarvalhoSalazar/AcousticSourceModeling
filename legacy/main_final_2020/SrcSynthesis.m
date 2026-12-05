function [N_Sourses_Radiation_dB,X,Y,src,kd,FIDX] = SrcSynthesis(f,f_disp,res,dist_src,k,dim_dom,src_0,N,U0...
            ,Zcaracteristica,a,ka,Pref)
% Este codigo sintetiza el campo radiado de N pistones con diferentes 
% parametros Thiele Small a partir de los calculos realizados en 
% Source_Modeling_with_Thiele_Small_Parameters.m

H_dir = @(nu) 2*besselj(1,nu)./nu;  % función de directividad
kd    = k.*dist_src;                % Numero de onda por separacion entre fuentes


% Distancia limite de los monopolos (Determinar que la longitud del arreglo no sobrepase las dimencione del dominio)

if ((N-1)*dist_src)/2 > dim_dom(1)
    disp (' El número de pistones excede las dimensiones del recinto o el monopolo se encuentra fuera del dominio');
    return
end

src = zeros(N,3);             % Matriz de coordenadas de los monopolos
lentgh_array = (N)*dist_src;  % Longitud del arreglo
src(1:N,1) = (((-lentgh_array+dist_src)/2) : dist_src : (lentgh_array/2)); % Crea las cordenadas del arreglo para X ya que y es constante

% Sound Field reconstruction (CREANDO EL DOMINIO)

x_room = (0:res:dim_dom(1));
y_room = (0:res:dim_dom(2));
% z_room = (0:res:dim_dom(3));
y_room = fliplr(y_room);

x_room = x_room -(src_0(1));
y_room = y_room-(src_0(2));
% z_room = z_room-(src_0(3));
[X,Y] = meshgrid(x_room,y_room);

% Es necesario inicializar las diferentes magnitudes ya que cada uno de los pistones va a exibir una
% magnitud y un angulo diferente 


r = zeros(size(X,1),size(X,2),N);               % Inicializando matrices en 0
Synt_theta = zeros(size(X,1),size(X,2),N);      % Inicializando matrices en 0
Np = zeros(length(x_room),length(y_room),N);    
NP = zeros(length(x_room),length(y_room));
NPP = zeros(length(x_room),length(y_room),length(f_disp));
FIDX = zeros(1,length(f_disp));                 % Vector de posicion de frecuencias


% tic
for F = 1:length(f_disp)
    
    NP = zeros(length(x_room),length(y_room));
    [~ , f_idx] = min(abs(f_disp(F) - f));
    FIDX(F) = f_idx; 
    
    for n_idx = 1:size(src,1)

        x_scr = x_room - src(n_idx,1);
        y_scr = y_room - src(n_idx,2);

        [X_s,Y_s] = meshgrid(x_scr,y_scr);

        r = sqrt(X_s.^2 + Y_s.^2);
        Synt_theta = atan(X_s./Y_s);
        Synt_theta(isnan(Synt_theta)) = eps;
        Synt_theta(Synt_theta==0) = eps;

        Np(:,:,n_idx) =  U0(n_idx,f_idx).*(1j/2)*Zcaracteristica*a(n_idx,1).*ka(n_idx,f_idx).*...
                    H_dir(ka(n_idx,f_idx).*sin(Synt_theta)).*...
                    exp(-1j*k(n_idx,f_idx).*r)./r;   

        NP = NP + Np(:,:,n_idx);
    end
    
        NPP(:,:,F) = NP;
        
end
% toc

N_Sourses_Radiation_dB = 20*log10(abs(NPP)./Pref);

end


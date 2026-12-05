% clear ; clc; close all;

THETA = importdata('Pruebas\Prueba 1\Equal Sources 1-0.06 m\THETA.mat');

% IMPORTANDO DATOS DE FUENTES IGUALES
EqualSources_FrequencyResponse = importdata('Pruebas\Prueba 1\Equal Sources 1-0.06 m\EqualSurces_FrequencyResponse_1m_0deg.mat');
EqualSources_DI = importdata('Pruebas\Prueba 1\Equal Sources 1-0.06 m\EqualSurces_DI.mat');
EqualSurces_SourceRadiationdB = importdata('Pruebas\Prueba 1\Equal Sources 1-0.06 m\EqualSurces_Source_Radiation_dB.mat');
EqualSurces_SourcesSynthesisdB100Hz = importdata('Pruebas\Prueba 1\Equal Sources 1-0.06 m\EqualSurces_Sources_Synthesis_dB_100Hz.mat');
EqualSurces_SourcesSynthesisdB1000Hz = importdata('Pruebas\Prueba 1\Equal Sources 1-0.06 m\EqualSurces_Sources_Synthesis_dB_1000Hz.mat');
EqualSurces_SourcesSynthesisdB1800Hz = importdata('Pruebas\Prueba 1\Equal Sources 1-0.06 m\EqualSurces_Sources_Synthesis_dB_1800Hz.mat');


% IMPORTANDO DATOS DE FUENTES CON BL DIFERENTE
DifferentSources_FrequencyResponse = importdata('Pruebas\Prueba 1\Bl 1-0.06 m\DifferentSurces_FrequencyResponse_1m_0deg.mat');
DifferentSources_DI = importdata('Pruebas\Prueba 1\Bl 1-0.06 m\DifferentSurces_DI.mat');
DifferentSources_SourceRadiationdB = importdata('Pruebas\Prueba 1\Bl 1-0.06 m\DifferentSurces_Source_Radiation_dB.mat');
DifferentSurces_SourcesSynthesisdB100Hz  = importdata('Pruebas\Prueba 1\Bl 1-0.06 m\DifferentSurces_Sources_Synthesis_dB_100Hz.mat');
DifferentSurces_SourcesSynthesisdB1000Hz  = importdata('Pruebas\Prueba 1\Bl 1-0.06 m\DifferentSurces_Sources_Synthesis_dB_1000Hz.mat');
DifferentSurces_SourcesSynthesisdB1800Hz  = importdata('Pruebas\Prueba 1\Bl 1-0.06 m\DifferentSurces_Sources_Synthesis_dB_1800Hz.mat');

OCTAVAS = [31.5 63 125 250 500 1000 2000 4000 8000 16000];  % Octavas
fmin = round(OCTAVAS./sqrt(2));                             % Frecuencia inferior octavas
fmax = round(OCTAVAS.*sqrt(2));                             % Frecuencia superior octavas
d_theta = pi/300;                                           % Diferencial de theta
df = 1;

f = min(fmin):df:max(fmax);                                 % Vector de frecuencias [HZ]  
theta = pi/2:-d_theta:-pi/2;                                % Vector que representa el dominio polar (Semiesfera - Radiacion Frontal)

%%
close all

EMC = zeros(length(f),1);

for F = 1:length(f)
    EMC(F) = immse(EqualSurces_SourceRadiationdB(F,:),DifferentSources_SourceRadiationdB(F,:));
end

[MAX_EMC,freq1] = max(EMC);
[MIN_EMC,freq2] = min(EMC);
freq1 = freq1+21; 
freq2 = freq2+21; 

figure()
semilogx(f,EMC),axis tight, grid on
title({'Mean Squared Error'...
    ,['Max EMC = ',num2str(MAX_EMC),' , ','F  = ',num2str(freq1),'Hz']...
    ,['Min EMC = ',num2str(min(EMC)),' , ','F  = ',num2str(freq2),'Hz']}...
    ,'Fontname','Times','FontSize', 12,'fontweight','bold')  
xlabel('Frequency [Hz]','Fontname','Times','FontSize', 12,'fontweight','bold')
ylabel('Mean Squared Error','Fontname','Times','FontSize', 12,'fontweight','bold')

figure()
semilogx(f,EqualSources_FrequencyResponse)
title({'Frequency Response'...
    ,['EMC = ',num2str(immse(EqualSources_FrequencyResponse,DifferentSources_FrequencyResponse))]...
    ,['r = 1','m']...
    ,['\theta = ',num2str(theta(theta_idx),2),'°']}...
    ,'Fontname','Times','FontSize', 12,'fontweight','bold')  
hold on
semilogx(f,DifferentSources_FrequencyResponse)
semilogx(f,EqualSources_FrequencyResponse-DifferentSources_FrequencyResponse,'k--')
xlabel('Frequency [Hz]','Fontname','Times','FontSize', 12,'fontweight','bold')
ylabel('SPL [dB]','Fontname','Times','FontSize', 12,'fontweight','bold')
ylim([-20 120])
xlim([min(f) max(f)])
legend('Equal Sources','Different Bl','Difference')
grid on


figure()
semilogx(f,EqualSources_DI)
title({'Directivity Index'...
    ,['EMC = ',num2str(immse(EqualSources_DI,DifferentSources_DI))]...
    ,['r = 1','m']...
    ,['\theta = ',num2str(theta(theta_idx),2),'°']}...
    ,'Fontname','Times','FontSize', 12,'fontweight','bold')  
hold on
semilogx(f,DifferentSources_DI)
semilogx(f,EqualSources_DI-DifferentSources_DI,'k--')
xlabel('Frequency [Hz]','Fontname','Times','FontSize', 12,'fontweight','bold')
ylabel('SPL [dB]','Fontname','Times','FontSize', 12,'fontweight','bold')
xlim([min(f) max(f)])
legend('Equal Sources','Different Bl','Difference','Location','northwest')
grid on


%%

% f_disp = 1454;
f_disp = 1454;
N = 4;
dist_src = 0.06;
[~ , f_idx] = min(abs(f_disp - f));

figure()
ax = polaraxes;
hold on
polarplot(mean(THETA),EqualSurces_SourceRadiationdB(f_idx,:))
polarplot(mean(THETA),DifferentSources_SourceRadiationdB(f_idx,:))
ax.ThetaZeroLocation = 'top';
thetalim(rad2deg([theta(end) theta(1)]))
title({'Directivity of the Sources Sythesis',...
[' f = ',num2str(f(f_idx)),'Hz',...
' , ',...
' N = ', num2str(N),...
' , ',...
'Distance = 1','m',...
' , ',...
'Distance Between Sources = ', num2str(dist_src),'m'...
, ' , '... 
,'EMC = ',num2str(immse(EqualSurces_SourceRadiationdB(f_idx,:),DifferentSources_SourceRadiationdB(f_idx,:)))]})
legend('Equal Sources','Different Sources')
thetaticks(-180:10:180)
rticks(0:10:130)


%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%5

figure()
subplot 131
pcolor(X,Y,EqualSurces_SourcesSynthesisdB100Hz);
axis equal; caxis([90 100])
title({'Synthesized SPL Field Equal Sources',['ka = ' num2str(ka(1,f_idx)')],['f = 100','Hz']},'FontSize',17);
shading interp; colorbar; set(gca, 'FontSize',10);
xlabel('X (m)','FontSize',24); ylabel('Y (m)','FontSize',24)
xlim([X(1,1), X(end,end)]); ylim([Y(end,end), Y(1,1)])
hold on;
plot(src(:,1),src(:,2),'md')
colormap jet

subplot 132
pcolor(X,Y,DifferentSurces_SourcesSynthesisdB100Hz);
axis equal; caxis([90 100])
title({'Synthesized SPL Field Different Sources',['ka = ' num2str(ka(1,f_idx)')],['f = 100','Hz']},'FontSize',17);
shading interp; colorbar; set(gca, 'FontSize',10);
xlabel('X (m)','FontSize',24); ylabel('Y (m)','FontSize',24)
xlim([X(1,1), X(end,end)]); ylim([Y(end,end), Y(1,1)])
hold on;
plot(src(:,1),src(:,2),'md')
colormap jet

subplot 133
pcolor(X,Y,EqualSurces_SourcesSynthesisdB100Hz-DifferentSurces_SourcesSynthesisdB100Hz);
axis equal; %caxis([-20 20])
title({'Synthesized SPL Field Difference',['ka = ' num2str(ka(1,f_idx)')],['f = 100','Hz']...
    ,['EMC = ',num2str(immse(EqualSurces_SourcesSynthesisdB100Hz,DifferentSurces_SourcesSynthesisdB100Hz))]},'FontSize',17);
shading interp; colorbar; set(gca, 'FontSize',10);
xlabel('X (m)','FontSize',24); ylabel('Y (m)','FontSize',24)
xlim([X(1,1), X(end,end)]); ylim([Y(end,end), Y(1,1)])
hold on;
plot(src(:,1),src(:,2),'md')
colormap jet

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


figure()
subplot 131
pcolor(X,Y,EqualSurces_SourcesSynthesisdB1000Hz);
axis equal; caxis([90 100])
title({'Synthesized SPL Field Equal Sources',['ka = ' num2str(ka(1,f_idx)')],['f = 1000','Hz']},'FontSize',17);
shading interp; colorbar; set(gca, 'FontSize',10);
xlabel('X (m)','FontSize',24); ylabel('Y (m)','FontSize',24)
xlim([X(1,1), X(end,end)]); ylim([Y(end,end), Y(1,1)])
hold on;
plot(src(:,1),src(:,2),'md')
colormap jet

subplot 132
pcolor(X,Y,DifferentSurces_SourcesSynthesisdB1000Hz);
axis equal; caxis([90 100])
title({'Synthesized SPL Field Different Sources',['ka = ' num2str(ka(1,f_idx)')],['f = 1000','Hz']},'FontSize',17);
shading interp; colorbar; set(gca, 'FontSize',10);
xlabel('X (m)','FontSize',24); ylabel('Y (m)','FontSize',24)
xlim([X(1,1), X(end,end)]); ylim([Y(end,end), Y(1,1)])
hold on;
plot(src(:,1),src(:,2),'md')
colormap jet

subplot 133
pcolor(X,Y,EqualSurces_SourcesSynthesisdB1000Hz-DifferentSurces_SourcesSynthesisdB1000Hz);
axis equal;% caxis([-20 20])
title({'Synthesized SPL Field Difference',['ka = ' num2str(ka(1,f_idx)')],['f = 1000','Hz']...
    ,['EMC = ',num2str(immse(EqualSurces_SourcesSynthesisdB1000Hz,DifferentSurces_SourcesSynthesisdB1000Hz))]},'FontSize',17);
shading interp; colorbar; set(gca, 'FontSize',10);
xlabel('X (m)','FontSize',24); ylabel('Y (m)','FontSize',24)
xlim([X(1,1), X(end,end)]); ylim([Y(end,end), Y(1,1)])
hold on;
plot(src(:,1),src(:,2),'md')
colormap jet


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


figure()
subplot 131
pcolor(X,Y,EqualSurces_SourcesSynthesisdB1800Hz);
axis equal; caxis([90 100])
title({'Synthesized SPL Field Equal Sources',['ka = ' num2str(ka(1,f_idx)')],['f = 1800','Hz']},'FontSize',17);
shading interp; colorbar; set(gca, 'FontSize',10);
xlabel('X (m)','FontSize',24); ylabel('Y (m)','FontSize',24)
xlim([X(1,1), X(end,end)]); ylim([Y(end,end), Y(1,1)])
hold on;
plot(src(:,1),src(:,2),'md')
colormap jet

subplot 132
pcolor(X,Y,DifferentSurces_SourcesSynthesisdB1800Hz);
axis equal; caxis([90 100])
title({'Synthesized SPL Field Different Sources',['ka = ' num2str(ka(1,f_idx)')],['f = 1800','Hz']},'FontSize',17);
shading interp; colorbar; set(gca, 'FontSize',10);
xlabel('X (m)','FontSize',24); ylabel('Y (m)','FontSize',24)
xlim([X(1,1), X(end,end)]); ylim([Y(end,end), Y(1,1)])
hold on;
plot(src(:,1),src(:,2),'md')
colormap jet

subplot 133
pcolor(X,Y,EqualSurces_SourcesSynthesisdB1800Hz-DifferentSurces_SourcesSynthesisdB1800Hz);
axis equal; %caxis([-20 20])
title({'Synthesized SPL Field Difference',['ka = ' num2str(ka(1,f_idx)')],['f = 1800','Hz']...
    ,['EMC = ',num2str(immse(EqualSurces_SourcesSynthesisdB1800Hz,DifferentSurces_SourcesSynthesisdB1800Hz))]},'FontSize',17);
shading interp; colorbar; set(gca, 'FontSize',10);
xlabel('X (m)','FontSize',24); ylabel('Y (m)','FontSize',24)
xlim([X(1,1), X(end,end)]); ylim([Y(end,end), Y(1,1)])
hold on;
plot(src(:,1),src(:,2),'md')
colormap jet

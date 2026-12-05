% clear;clc;close all;

% PI: Matriz de patron de directividad en dB por frecuencia para 3 fuentes
% iguales con una separacion entre ellas de 0.06m medido a 1 metro
PI = importdata('P_EqualSources_1m_006m_dB.mat'); 
P = importdata('P_DiferentSources_1m_006m_dB.mat');
f = 22:22627;                 % Vector de frecuencias [HZ]  

% P = Source_Radiation_dB_T;

MAX_CORRELATION_DIRECTIVITY_PATTERNS = zeros(1,length(f));
MAX_AUTOCORRELATION_DIRECTIVITY_PATTERNS = zeros(1,length(f));

tic
for F = 1:length(f)
    MAX_AUTOCORRELATION_DIRECTIVITY_PATTERNS(F) = max(xcorr(PI(F,:),PI(F,:)));
    MAX_CORRELATION_DIRECTIVITY_PATTERNS(F) = max(xcorr(P(F,:),PI(F,:)));
end
toc

N_MAX_CORRELATION_DIRECTIVITY_PATTERNS = MAX_CORRELATION_DIRECTIVITY_PATTERNS;%/(max(MAX_CORRELATION_DIRECTIVITY_PATTERNS));
N_MAX_AUTOCORRELATION_DIRECTIVITY_PATTERNS = MAX_AUTOCORRELATION_DIRECTIVITY_PATTERNS;%/(max(MAX_AUTOCORRELATION_DIRECTIVITY_PATTERNS));

figure()
semilogx(f,N_MAX_AUTOCORRELATION_DIRECTIVITY_PATTERNS,'b'),axis tight, grid on
hold on
semilogx(f,N_MAX_CORRELATION_DIRECTIVITY_PATTERNS,'r'),axis tight, grid on
ylabel('Correlation Index','Fontname','Times','FontSize', 13,'fontweight','bold')
semilogx(f,N_MAX_AUTOCORRELATION_DIRECTIVITY_PATTERNS-N_MAX_CORRELATION_DIRECTIVITY_PATTERNS,'k--'),axis tight, grid on
xlabel('Frequency [Hz]','Fontname','Times','FontSize', 13,'fontweight','bold')
ylabel('Correlation Index','Fontname','Times','FontSize', 13,'fontweight','bold')
legend('Autocorrelation','Correlation','Difference')
% ylim([-0.1 1])

d_theta = pi/300;             % Diferencial de theta
theta = pi/2:-d_theta:-pi/2;  % Vector que representa el dominio polar (Semiesfera - Radiacion Frontal)
theta = rad2deg(theta);

MAX_CORRELATION_FREQUENCY_RESPONSES = zeros(1,length(theta));
MAX_AUTOCORRELATION_FREQUENCY_RESPONSES = zeros(1,length(theta));

tic
for DEG = 1:length(theta)
    MAX_AUTOCORRELATION_FREQUENCY_RESPONSES(DEG) = max(xcorr(PI(:,DEG),PI(:,DEG)));
    MAX_CORRELATION_FREQUENCY_RESPONSES(DEG) = max(xcorr(P(:,DEG),PI(:,DEG)));
end
toc

N_MAX_CORRELATION_FREQUENCY_RESPONSES = MAX_CORRELATION_FREQUENCY_RESPONSES;%/(max(MAX_CORRELATION_FREQUENCY_RESPONSES));
N_MAX_AUTOCORRELATION_FREQUENCY_RESPONSES = MAX_AUTOCORRELATION_FREQUENCY_RESPONSES;%/(max(MAX_AUTOCORRELATION_FREQUENCY_RESPONSES));

figure()
hold on
plot(theta,N_MAX_AUTOCORRELATION_FREQUENCY_RESPONSES,'b'),axis tight, grid on
plot(theta,N_MAX_CORRELATION_FREQUENCY_RESPONSES,'r'),axis tight, grid on
ylabel('Correlation Index','Fontname','Times','FontSize', 13,'fontweight','bold')
plot(theta,N_MAX_AUTOCORRELATION_FREQUENCY_RESPONSES-N_MAX_CORRELATION_FREQUENCY_RESPONSES,'k--'),axis tight, grid on
xlabel('Theta [Deg]','Fontname','Times','FontSize', 13,'fontweight','bold')
ylabel('Correlation Index','Fontname','Times','FontSize', 13,'fontweight','bold')
legend('Autocorrelation','Correlation','Difference')
% ylim([-0.1 1])

%%
% title({'Correlation Between the Sintetised Field of the directivity patterns of a Line Array with the same Thiele Small Parameters And other with a Little Variations'...
%     ,['Sources = ', num2str(N)]...
%     ,'Medition Point [m] = 1'...
%     ,['Distance Between Sources [m] = ', num2str(dist_src)]}...
%     ,'Fontname','Times','FontSize', 12,'fontweight','bold')

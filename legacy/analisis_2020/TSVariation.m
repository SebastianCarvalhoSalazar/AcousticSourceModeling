N = 2000;  % Número de pistones

% Thiele Small Dayton Audio PC68-4

Blb = 2.412;                        % Parametro medido(media)
Bla = Blb*0.306;                    % Desviacion stnd

Reb = 4.75;                         % Parametro medido(media)
Rea = Reb*0.0073;                   % Desviacion stnd

Mmsb = 1.89e-3;                     % Parametro medido(media)
Mmsa = Mmsb*0.0512;                 % Desviacion stnd

Cmcb = 0.999e-3;                    % Parametro medido(media)
Cmca = Cmcb*0.0757;                 % Desviacion stnd

Rmcb = 0.481;                       % Parametro medido(media)
Rmca = Rmcb*0.0747;                 % Desviacion stnd

STD_BL  = zeros(1,N);
MEAN_BL = zeros(1,N);

STD_Re  = zeros(1,N);
MEAN_Re = zeros(1,N);

STD_Mms  = zeros(1,N);
MEAN_Mms = zeros(1,N);

STD_Cmc  = zeros(1,N);
MEAN_Cmc = zeros(1,N);

STD_Rmc  = zeros(1,N);
MEAN_Rmc = zeros(1,N);



for N_SRC = 1:N
    
    Bl = Bla.*randn(N_SRC,1) + Blb;      % [Tm] para no variar cambiar Bla por 0
    STD_BL(N_SRC) = std(Bl);
    MEAN_BL(N_SRC) = mean(Bl);
    
    Re =  Rea.*randn(N_SRC,1) + Reb;     % [Ohms] para no vari ar cambiar Rea por 0
    STD_Re(N_SRC) = std(Re);
    MEAN_Re(N_SRC) = mean(Re);
    
    Mms  = Mmsa.*randn(N_SRC,1) + Mmsb;  % [kg] para no variar cambiar Mmsa por 0
    STD_Mms(N_SRC) = std(Mms);
    MEAN_Mms(N_SRC) = mean(Mms);
    
    Cmc = Cmca.*randn(N_SRC,1) + Cmcb;   % [mm/N] para no variar cambiar Cmca por 0
    STD_Cmc(N_SRC) = std(Cmc);
    MEAN_Cmc(N_SRC) = mean(Cmc);
    
    Rmc = Rmca.*randn(N_SRC,1) + Rmcb;       % [Ns/m] para no variar cambiar Rmca por 0
    STD_Rmc(N_SRC) = std(Rmc);
    MEAN_Rmc(N_SRC) = mean(Rmc);
    
end


Xplot=100;
Yplot=70;
width=1200;
height=600;

figure(1)

subplot(311)
plot(1:N,STD_BL,'k')
title('Statistical Parameters Bl Distribution','Fontname','Times','FontSize', 12,'fontweight','bold')
ylabel('Standard deviation','Fontname','Times','FontSize', 13,'fontweight','bold')
axis tight
grid on

subplot(312)
plot(1:N,MEAN_BL,'k')
ylabel('Mean','Fontname','Times','FontSize', 13,'fontweight','bold')
axis tight
grid on

subplot(313)
plot(1:N,(STD_BL./MEAN_BL).*100,'k')
xlabel('Number Of Sources','Fontname','Times','FontSize', 13,'fontweight','bold')
ylabel('Percentage','Fontname','Times','FontSize', 13,'fontweight','bold')
axis tight
grid on

set(gcf,'position',[Xplot,Yplot,width,height])

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% // %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figure(2)

subplot(311)
plot(1:N,STD_Re,'k')
title('Statistical Parameters Re Distribution','Fontname','Times','FontSize', 12,'fontweight','bold')
ylabel('Standard deviation','Fontname','Times','FontSize', 13,'fontweight','bold')
axis tight
grid on

subplot(312)
plot(1:N,MEAN_Re,'k')
ylabel('Mean','Fontname','Times','FontSize', 13,'fontweight','bold')
axis tight
grid on

subplot(313)
plot(1:N,(STD_Re./MEAN_Re).*100,'k')
xlabel('Number Of Sources','Fontname','Times','FontSize', 13,'fontweight','bold')
ylabel('Percentage','Fontname','Times','FontSize', 13,'fontweight','bold')
axis tight
grid on

set(gcf,'position',[Xplot,Yplot,width,height])

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% // %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figure(3)

subplot(311)
plot(1:N,STD_Mms,'k')
title('Statistical Parameters Mms Distribution','Fontname','Times','FontSize', 12,'fontweight','bold')
ylabel('Standard deviation','Fontname','Times','FontSize', 13,'fontweight','bold')
axis tight
grid on

subplot(312)
plot(1:N,MEAN_Mms,'k')
ylabel('Mean','Fontname','Times','FontSize', 13,'fontweight','bold')
axis tight
grid on

subplot(313)
plot(1:N,(STD_Mms./MEAN_Mms).*100,'k')
xlabel('Number Of Sources','Fontname','Times','FontSize', 13,'fontweight','bold')
ylabel('Percentage','Fontname','Times','FontSize', 13,'fontweight','bold')
axis tight
grid on
   
set(gcf,'position',[Xplot,Yplot,width,height])

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% // %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figure(4)

subplot(311)
plot(1:N,STD_Cmc,'k')
title('Statistical Parameters Cmc Distribution','Fontname','Times','FontSize', 12,'fontweight','bold')
ylabel('Standard deviation','Fontname','Times','FontSize', 13,'fontweight','bold')
axis tight
grid on

subplot(312)
plot(1:N,MEAN_Cmc,'k')
ylabel('Mean','Fontname','Times','FontSize', 13,'fontweight','bold')
axis tight
grid on

subplot(313)
plot(1:N,(STD_Cmc./MEAN_Cmc).*100,'k')
xlabel('Number Of Sources','Fontname','Times','FontSize', 13,'fontweight','bold')
ylabel('Percentage','Fontname','Times','FontSize', 13,'fontweight','bold')
axis tight
grid on

set(gcf,'position',[Xplot,Yplot,width,height])

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% // %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figure(5)

subplot(311)
plot(1:N,STD_Rmc,'k')
title('Statistical Parameters Rmc Distribution','Fontname','Times','FontSize', 12,'fontweight','bold')
ylabel('Standard deviation','Fontname','Times','FontSize', 13,'fontweight','bold')
axis tight
grid on

subplot(312)
plot(1:N,MEAN_Rmc,'k')
ylabel('Mean','Fontname','Times','FontSize', 13,'fontweight','bold')
axis tight
grid on

subplot(313)
plot(1:N,(STD_Rmc./MEAN_Rmc).*100,'k')
xlabel('Number Of Sources','Fontname','Times','FontSize', 13,'fontweight','bold')
ylabel('Percentage','Fontname','Times','FontSize', 13,'fontweight','bold')
axis tight
grid on

set(gcf,'position',[Xplot,Yplot,width,height])

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% // %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

saveas(figure(1),'Statistical Parameters Ts Distribution\Statistical parameters Bl distribution.png')
saveas(figure(2),'Statistical Parameters Ts Distribution\Statistical parameters Re distribution.png')
saveas(figure(3),'Statistical Parameters Ts Distribution\Statistical parameters Mms distribution.png')
saveas(figure(4),'Statistical Parameters Ts Distribution\Statistical parameters Cmc distribution.png')
saveas(figure(5),'Statistical Parameters Ts Distribution\Statistical parameters Rmc distribution.png')



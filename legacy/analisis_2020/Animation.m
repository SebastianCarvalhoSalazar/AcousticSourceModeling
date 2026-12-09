% clear; close ; clc;

Xplot=10;
Yplot=55;
width=1350;
height=620;

X = importdata('X.mat');
Y = importdata('Y.mat');
z = importdata('P.mat');
src = importdata('src.mat');

obj = VideoWriter('Animation.avi');
obj.Quality = 100;
obj.FrameRate = 30;
open(obj);

figure();

set(gcf,'position',[Xplot,Yplot,width,height]);
xlabel('X (m)');
ylabel('Y (m)');
zlabel('Z (m)');
set(gca,'FontSize',12);
set(gca,'FontWeight','Bold');
xticks(-3:0.5:3);
yticks(0:0.5:6);
grid on;
% axis equal;
ZZ = zeros(121,121,10);

for SRC = 1:10

    ZZ = ZZ + z(:,:,SRC);
%     CX = X + src(1,SRC);
    
    for D = 1:length(X)-61

        hold on;
             
        title({'Synthesized SPL Field'...
        ,'Distance Between Sources = 0.089m'...   
        ,['ka = 0.39989'...
        ,' , ','kd = 1.618']...
        ,'f = 1KHz'...
        ,['N = ',num2str(SRC)]},'FontName','Times','FontSize',14);

        plot(src(SRC,1),src(SRC,2),'md')
        
        XX = X(121-D*2:121,61-D:61+D);
        YY = Y(121-D*2:121,61-D:61+D);
        zz = ZZ(121-D*2:121,61-D:61+D); 
        
        pcolor(XX,YY,20*log10(abs(zz)./20e-6));
        colormap jet; colorbar; 
        shading interp;
        xlim([X(1,1), X(end,end)]); ylim([Y(end,end), Y(1,1)])
        ylim([0  6]);
        caxis([80 115]); 
        f = getframe(gcf);
        writeVideo(obj,f); 
        pause(1e-3)
        
    end
    
end

hold off;
obj.close();

%%

clear; close ; clc;

Xplot=10;
Yplot=55;
width=1350;
height=620;

x = linspace(0,1,100);
y = linspace(0,2,200);
t = linspace(0,1,60);
z = zeros(length(x),length(y),length(t));

for cnt = 1:length(t)
    z(:,:,cnt) = sin(2 * pi * x' / 0.5) * cos(2 * pi * y / 0.3) * t(cnt);
end

[Y,X] = meshgrid(y,x);

obj = VideoWriter('Animation.avi');
obj.Quality = 100;
obj.FrameRate = 60;
open(obj);

figure();
set(gcf,'position',[Xplot,Yplot,width,height]);

for cnt = 1:length(t)
    
    surf(X,Y,z(:,:,cnt));
    shading interp;
    xlabel('X (m)');
    ylabel('Y (m)');
    zlabel('Z (m)');
    zlim([min(min(min(z))) max(max(max(z)))]);
    set(gca,'FontSize',12);
    set(gca,'FontWeight','Bold');
    colormap jet;
    title(num2str(t(cnt),'time  = %4.3f [Sec]'));
    caxis([-1 1])
    hold off;
    colorbar;
    
    f = getframe(gcf);
    writeVideo(obj,f);
    pause(1e-6);
    
end

obj.close();


%%

clear; close ; clc;

Xplot=10;
Yplot=55;
width=1350;
height=620;

X = importdata('X_s.mat');
Y = importdata('Y_s.mat');
z = importdata('P.mat');
z = 20*log10(abs(z)./2e-6);
src = importdata('src.mat');

obj = VideoWriter('Animation.avi');
obj.Quality = 100;
obj.FrameRate = 60;
open(obj);

figure();
set(gcf,'position',[Xplot,Yplot,width,height]);
grid on;
xlabel('X (m)');
ylabel('Y (m)');
zlabel('Z (m)');
set(gca,'FontSize',12);
set(gca,'FontWeight','Bold');
colorbar; colormap jet; 
hold on;


for D = 1:length(X)-1
    
    hold on;
    pcolor(X(1:D+1,1:D+1),Y(1:D+1,1:D+1),z(1:D+1,1:D+1));
    plot(src(1,1),src(1,2),'md')
    shading interp;
    xlim([X(1,1), X(end,end)]); ylim([Y(end,end), Y(1,1)])
    zlim([0  6]);
    caxis([30 120])
    
    hold off;
    f = getframe(gcf);
    writeVideo(obj,f); 
    
end

obj.close();

%%

clear; close ; clc;

Xplot=10;
Yplot=55;
width=1350;
height=620;

X = importdata('X_s.mat');
Y = importdata('Y_s.mat');
z = importdata('P.mat');
z = 20*log10(abs(z)./2e-6);
% z = abs(z);
src = importdata('src.mat');

obj = VideoWriter('Animation.avi');
obj.Quality = 100;
obj.FrameRate = 20;
open(obj);

figure();
set(gcf,'position',[Xplot,Yplot,width,height]);
xlabel('X (m)');
ylabel('Y (m)');
zlabel('Z (m)');
set(gca,'FontSize',12);
set(gca,'FontWeight','Bold');
colorbar; colormap jet; 
xticks(-3:0.5:3);
yticks(0:0.5:6);
grid on;
axis equal;
% ZZ = zeros(121,121,2);

for SRC = 1:1
    
%     ZZ = abs(ZZ + z(:,:,SRC));
    
    for D = 1:length(X)-61

        hold on;
         
        plot(src(SRC,1),src(SRC,2),'md')
        
        XX = X(121-D:121,61-D:61+D);
        YY = Y(121-D:121,61-D:61+D);
        zz = z(121-D:121,61-D:61+D,1); 
        
        pcolor(XX,YY,zz);
        
        shading interp;
        xlim([X(1,1), X(end,end)]); ylim([Y(end,end), Y(1,1)])
        ylim([0  6]);
%         caxis([2e-6 1]); 
        caxis([30 130]); 
        f = getframe(gcf);
        writeVideo(obj,f); 

    end

    for D = 1:length(X)-61
        XX = X(61-D:62-D,1:end);
        YY = Y(61-D:62-D,1:end);
        zz = z(61-D:62-D,1:end,SRC);
        
        pcolor(XX,YY,zz);
        
        shading interp;
        xlim([X(1,1), X(end,end)]); ylim([Y(end,end), Y(1,1)])
        ylim([0  6]);
%         caxis([2e-6 1]);
        caxis([30 130]); 
        f = getframe(gcf);
        writeVideo(obj,f); 

    end
end

hold off;
obj.close();
%     pcolor(X(61-D:62-D,1:end),Y(61-D:62-D,1:end),z(61-D:62-D,1:end));

%%
% 
%    title({'Synthesized SPL Field'...
%         ,['Distance Between Sources = ',num2str(dist_src)]...   
%         ,['ka = ' num2str(ka(1,f_idx)')...
%         ,' , ','kd = ',num2str(kd(1,f_idx)') ]...
%         ,'f = 1KHz'...
%         ,['N = ',num2str(SRC)]},'FontSize',14);
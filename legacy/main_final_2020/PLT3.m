function [] = PLT3(CDist,ITER,TS_VAR,f,X,Y,N_Sourses_Radiation_dB,ka,src,kd,FIDX)
close all;
STR_ITER = num2str(ITER);
Xplot=5;
Yplot=20;
width=1400;
height=660;

for F = 1:length(FIDX)

    figure(F)
    hold on  
    pcolor(X,Y,N_Sourses_Radiation_dB(:,:,F));  
    [x,r1] = pol2cart(-pi/2:pi/180:pi/2,CDist(F));
    line(r1,x,'color','k','LineStyle','--','LineWidth',2)
    title({'Synthesized SPL Field',['ka = ' num2str(ka(1,FIDX(F))')...
        ,' , ','kd = ',num2str(kd(1,FIDX(F))') ...
        ,' , ','f = ',num2str(f(FIDX(F))),'Hz']},'FontSize',17);
%     axis equal; 
%     caxis([60 95]) % sin linea
      caxis([70 110]) % con linea
    shading interp; colorbar; set(gca, 'FontSize',21);
    xlabel('X (m)','FontSize',24); ylabel('Y (m)','FontSize',24)
    xlim([X(1,1), X(end,end)]); ylim([Y(end,end), Y(1,1)])
    hold on;
    plot(src(:,1),src(:,2),'md')
    colormap jet
    set(gcf,'position',[Xplot,Yplot,width,height])

if TS_VAR == 1
        
    saveas(figure(F),append(append('Equal Sources\',STR_ITER,'\Ref_Pcolor_Synthesized_SPL_Field_',num2str(f(FIDX(F)))),'Hz.png'))

    
elseif TS_VAR == 2
    
    saveas(figure(F),append(append('Different Sources ALL\',STR_ITER,'\All_Pcolor_Synthesized_SPL_Field_',num2str(f(FIDX(F)))),'Hz.png'))

    
elseif TS_VAR == 3
    
    saveas(figure(F),append(append('Different Sources Bl\',STR_ITER,'\Bl_Pcolor_Synthesized_SPL_Field_',num2str(f(FIDX(F)))),'Hz.png'))

  
elseif TS_VAR == 4
    
    saveas(figure(F),append(append('Different Sources Re\',STR_ITER,'\Re_Pcolor_Synthesized_SPL_Field_',num2str(f(FIDX(F)))),'Hz.png'))

    
elseif TS_VAR == 5
    
    saveas(figure(F),append(append('Different Sources Mms\',STR_ITER,'\Mmd_Pcolor_Synthesized_SPL_Field_',num2str(f(FIDX(F)))),'Hz.png'))


elseif TS_VAR == 6
    
    saveas(figure(F),append(append('Different Sources Cmc\',STR_ITER,'\Cmc_Pcolor_Synthesized_SPL_Field_',num2str(f(FIDX(F)))),'Hz.png'))


elseif TS_VAR == 7
    
    saveas(figure(F),append(append('Different Sources Rmc\',STR_ITER,'\Rmc_Pcolor_Synthesized_SPL_Field_',num2str(f(FIDX(F)))),'Hz.png'))

else
    
    disp('   NO SE GUARDARA NADA   ')
end  
end
end


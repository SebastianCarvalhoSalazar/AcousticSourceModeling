function [] = PLT3_1(CDist,ITER,TS_VAR,f,X,Y,N_Sourses_Radiation_dB,ka,kd,FIDX)
close all;
STR_ITER = num2str(ITER);
Xplot=100;
Yplot=70;
width=1200;
height=600;

for F = 1:length(FIDX)

figure(F)
hold on
contourf(X,Y,N_Sourses_Radiation_dB(:,:,F));
[x,r1] = pol2cart(-pi/2:pi/180:pi/2,CDist(F));
line(r1,x,'color','k','LineStyle','--','LineWidth',2)
title({'Synthesized SPL Field',['ka = ' num2str(ka(1,FIDX(F))')...
    ,' , ','kd = ',num2str(kd(1,FIDX(F))') ...
    ,' , ','f = ',num2str(f(FIDX(F))),'Hz']},'FontSize',17);
xlabel('X (m)','FontSize',18); ylabel('Y (m)','FontSize',18)
shading interp; 
% axis equal
%     caxis([60 95])  % sin linea
      caxis([70 110]) % con linea
colormap jet; colorbar; 
ylim([0 max(max(Y))])
set(gcf,'position',[Xplot,Yplot,width,height])
    
    if TS_VAR == 1

        saveas(figure(F),append(append('Equal Sources\',STR_ITER,'\Ref_Contourf_Synthesized_SPL_Field_',num2str(f(FIDX(F)))),'Hz.png'))


    elseif TS_VAR == 2

        saveas(figure(F),append(append('Different Sources ALL\',STR_ITER,'\All_Contourf_Synthesized_SPL_Field_',num2str(f(FIDX(F)))),'Hz.png'))


    elseif TS_VAR == 3

        saveas(figure(F),append(append('Different Sources Bl\',STR_ITER,'\Bl_Contourf_Synthesized_SPL_Field_',num2str(f(FIDX(F)))),'Hz.png'))


    elseif TS_VAR == 4

        saveas(figure(F),append(append('Different Sources Re\',STR_ITER,'\Re_Contourf_Synthesized_SPL_Field_',num2str(f(FIDX(F)))),'Hz.png'))


    elseif TS_VAR == 5

        saveas(figure(F),append(append('Different Sources Mms\',STR_ITER,'\Mmd_Contourf_Synthesized_SPL_Field_',num2str(f(FIDX(F)))),'Hz.png'))


    elseif TS_VAR == 6

        saveas(figure(F),append(append('Different Sources Cmc\',STR_ITER,'\Cmc_Contourf_Synthesized_SPL_Field_',num2str(f(FIDX(F)))),'Hz.png'))


    elseif TS_VAR == 7

        saveas(figure(F),append(append('Different Sources Rmc\',STR_ITER,'\Rmc_Contourf_Synthesized_SPL_Field_',num2str(f(FIDX(F)))),'Hz.png'))

    else

        disp('   NO SE GUARDARA NADA   ')

    end

end
end


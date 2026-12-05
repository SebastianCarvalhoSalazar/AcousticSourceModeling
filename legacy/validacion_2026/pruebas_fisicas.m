% Pruebas independientes del modelo (MAIN FINAL / Ver.10) contra datasheet,
% mediciones REW y formulas de Beranek & Mellow (2012).
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','main_final_2020'));
printf('\n===== T0: forma cerrada A11/A21 vs producto explicito de matrices ABCD =====\n');
Re=3.4;Le=0.02e-3;Bl=1.93;Mms=0.0014;Cmc=0.9077e-3;Rmc=0.4282;Sd=0.00152;l=0.207;
ro=1.2041;c=344.0;aT=0.022;ST=pi*aT^2;a=sqrt(Sd/pi);
f=[50 140 500 1000 5000 15000]; w=2*pi*f;k=w/c;
Ze=Re+1i*w*Le; Mmd=Mms-16*ro*a^3/3; Zm=Rmc+1i*w*Mmd+1./(1i*w*Cmc);
Zam=((0.25*(k*aT).^2+1i*0.61*k*aT)*ro*c)/ST; Zs=ro*c/ST; g=k-1i*0.01*sqrt(f);
A11=((Zam.*(Ze.*(Sd.^2).*Zs.*cos(g*l)+(1i*sin(g*l)).*(Zm.*Ze+(Bl.^2)))+Zs.*(1i*Zs.*Ze.*(Sd.^2).*sin(g*l)+cos(g*l).*(Ze.*Zm+(Bl.^2))))./(Zs.*Bl.*Zam.*Sd));
A21=((Zam.*(Zs.*(Sd.^2).*cos(g*l)+1i.*Zm.*sin(g*l))+Zs.*(1i*Zs.*(Sd.^2).*sin(g*l)+Zm.*cos(g*l)))./(Zs.*Bl.*Sd.*Zam));
err=0;
for i=1:numel(f)
  M=[1 Ze(i);0 1]*[0 Bl;1/Bl 0]*[1 Zm(i);0 1]*[Sd 0;0 1/Sd]*[cos(g(i)*l) 1i*Zs*sin(g(i)*l); 1i*sin(g(i)*l)/Zs cos(g(i)*l)];
  e1=abs((M(1,1)+M(1,2)/Zam(i))-A11(i))/abs(A11(i)); e2=abs((M(2,1)+M(2,2)/Zam(i))-A21(i))/abs(A21(i));
  err=max([err e1 e2]);
end
printf('max error relativo = %.2e  -> %s\n', err, ok_str(err<1e-10));

printf('\n===== T1/T2: Peerless TA6FD00-04 (valores del codigo) =====\n');
printf('Datasheet: fs=140 Hz (+/-15%%), sensibilidad 83.9+/-1 dB @2.83V/1m (semiespacio), Xmax=1.0 mm\n');
printf('fs ideal 1/(2*pi*sqrt(Mms*Cms)) con Mms=1.4 g: %.1f Hz; con 1.43 g: %.1f Hz\n', 1/(2*pi*sqrt(0.0014*Cmc)), 1/(2*pi*sqrt(0.00143*Cmc)));
for L=[0 0.207]
  [f,~,ZE,~,~,~,~,~,PZAMdB,~,~,~,~,~,U0,~,X,ka,~,~,~,~,~,~,~,P1m] = SrcModeling(1,Bl,Re,Le,Mms,Cmc,Rmc,Sd,L,2.83);
  m = f>=60 & f<=400; ff=f(m); z=abs(ZE(m)); [zmax,ix]=max(z);
  i1k = find(f==1000); band = f>=500 & f<=2000;
  printf('Codigo (l=%.3f m): pico |ZE|=%.2f ohm en %.0f Hz | SPL 1m @1kHz=%.1f dB | prom.500-2k=%.1f dB | Xpico max(20-20k)=%.2f mm\n', ...
     L, zmax, ff(ix), P1m(i1k), 20*log10(sqrt(mean(10.^(P1m(band)/10)))), 1e3*sqrt(2)*max(abs(X)));
  if L==0, fcode=f; P1m_l0=P1m; end
end
% Referencia Beranek: baffle infinito, carga de radiacion exacta en ambas caras (2*Z_MR)
f=fcode; w=2*pi*f; k=w/c; ka=k*a; [R1,X1]=pistonZ(ka); ZMR=ro*c*Sd*(R1+1i*X1);
Zmt=Rmc+1i*w*Mmd+1./(1i*w*Cmc)+2*ZMR; Ze=Re+1i*w*Le; u=2.83*Bl./(Ze.*Zmt+Bl^2);
ZEref=Ze+Bl^2./Zmt; p=1i*w*ro*Sd.*u/(2*pi*1); SPL=20*log10(abs(p)/20e-6);
m=f>=60&f<=400; [zmax,ix]=max(abs(ZEref(m))); ff=f(m); i1k=find(f==1000); band=f>=500&f<=2000;
printf('Ref. Beranek (2*Z_MR exacta): pico |ZE|=%.2f ohm en %.0f Hz | SPL 1m @1kHz=%.1f dB | prom.500-2k=%.1f dB | Xpico max=%.2f mm\n', ...
  zmax, ff(ix), SPL(i1k), 20*log10(sqrt(mean(abs(p(band)).^2))/20e-6), 1e3*sqrt(2)*max(abs(u./(1i*w))));
printf('Ref. formula banda-masa p=rho*Bl*Sd*V/(2*pi*r*Re*Mms) (Mms=1.43 g): %.1f dB\n', 20*log10(ro*Bl*Sd*2.83/(2*pi*Re*0.00143)/20e-6));
for fx=[2000 5000 10000 20000]
  i=find(f==fx); printf('   f=%5d Hz: SPL codigo(l=0)=%.1f dB | ref Beranek(eje, sin D(theta))=%.1f dB | diferencia=%.1f dB\n', fx, P1m_l0(i), SPL(i), P1m_l0(i)-SPL(i));
end

printf('\n===== T4: Zam del codigo (extremo abierto sin pestana, ka<<1) vs piston en baffle (exacta) =====\n');
for kax=[0.1 0.5 1 2 5]
  [R1,X1]=pistonZ(kax); printf('ka=%.1f: codigo R=%.3f X=%.3f | exacta baffle R=%.3f X=%.3f\n', kax, kax^2/4, 0.61*kax, R1, X1);
end
printf('(ka=1 corresponde a f=%.0f Hz con a=%.4f m)\n', c/(2*pi*a), a);

printf('\n===== T5: indice de directividad de un piston =====\n');
for kax=[0.05 0.5 1 2 4]
  th=linspace(-pi/2,pi/2,181); th(th==0)=eps; D=2*besselj(1,kax*sin(th))./(kax*sin(th)); D(abs(th)<1e-12)=1;
  Qcode = 1/mean(D.^2);   % metodo del codigo: promedio plano sobre theta
  t=linspace(1e-9,pi/2,20001); Dt=2*besselj(1,kax*sin(t))./(kax*sin(t));
  Qsph = 4*pi/(2*pi*trapz(t, Dt.^2.*sin(t)));  % radiacion en semiespacio, integral sobre la esfera
  Qth = kax^2/(1-besselj(1,2*kax)/kax);
  printf('ka=%.2f: DI codigo=%.2f dB | DI integral esferica=%.2f dB | teoria Q=(ka)^2/(1-J1(2ka)/ka) -> %.2f dB\n', kax, 10*log10(Qcode), 10*log10(Qsph), 10*log10(Qth));
end
printf('Arreglo N=10, d=0.089 m: L=%.3f m; distancia de Rayleigh L^2/lambda: 1 kHz=%.1f m, 4 kHz=%.1f m (evaluacion a r=1 m)\n', 0.89, 0.89^2/(c/1000), 0.89^2/(c/4000));

printf('\n===== T3: Matriz_Total (Ver.10) vs mediciones REW (PC68-4) =====\n');
D = [fullfile(here,'..','validacion_ver10_2020') filesep];
meas = {'ZE_Aire_Libre_5gr.txt',0; 'ZE_Tubo_20.6CM.txt',0.207};
Re0=3.8;Le=0.304e-3;Mms=2.16e-3;Cmc=0.873e-3;Rmc=0.550;Sd=0.00212;Bl=2.579;
Tc=24.6;c=sqrt(1.4*8.31*(273.15+Tc)/29e-3);a=sqrt(Sd/pi);aT=0.0325;ST=0.0033;Zs=ro*c/ST;
for j=1:2
  Z=load([D meas{j,1}]); Z=Z(60:59444,:); f=Z(:,1)'; w=2*pi*f; k=w/c; l=meas{j,2};
  for ReX=[3.8 4.73]
    Ze=ReX+1i*w*Le; Mmd=Mms-16*ro*a^3/3; Zm=Rmc+1i*w*Mmd+1./(1i*w*Cmc);
    Zam=((0.25*(k*aT).^2+1i*0.61*k*aT)*ro*c)/ST; n=21*1.84e-5/Tc; al=(1/aT)*sqrt(w*n/(2*ro*c^2)); g=k-1i*al;
    A11=((Zam.*(Ze.*(Sd^2).*Zs.*cos(g*l)+(1i*sin(g*l)).*(Zm.*Ze+(Bl^2)))+Zs.*(1i*Zs.*Ze.*(Sd^2).*sin(g*l)+cos(g*l).*(Ze.*Zm+(Bl^2))))./(Zs*Bl*Zam*Sd));
    A21=((Zam.*(Zs.*(Sd^2).*cos(g*l)+1i.*Zm.*sin(g*l))+Zs.*(1i*Zs.*(Sd^2).*sin(g*l)+Zm.*cos(g*l)))./(Zs*Bl*Sd*Zam));
    ZE=A11./A21; zm=Z(:,2)'; m=f<400; [pm,im]=max(zm(m)); [pp,ip]=max(abs(ZE(m))); fm=f(m);
    e=abs(ZE)-zm; b1=f<1000; b2=f>=1000;
    printf('%-24s l=%.3f Re=%.2f: pico medido %.2f ohm @%.1f Hz | modelo %.2f ohm @%.1f Hz | RMS err |Z| 20-1k=%.2f ohm, 1k-20k=%.2f ohm | |Z| @10k medido %.2f modelo %.2f\n', ...
      meas{j,1}, l, ReX, pm, fm(im), pp, fm(ip), sqrt(mean(e(b1).^2)), sqrt(mean(e(b2).^2)), zm(find(f>=10000,1)), abs(ZE(find(f>=10000,1))));
  end
  printf('   |Z| medido min (Re aparente) 20-60 Hz: %.2f ohm\n', min(zm(f<60)));
end

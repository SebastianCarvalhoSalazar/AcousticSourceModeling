% T6: pressure matching (pinv) del repositorio AcousticBeamforming: condicionamiento,
% esfuerzo de las fuentes frente a delay-and-sum (DS), contraste zona brillante/oscura
% y efecto de una regularizacion de Tikhonov. Geometria y objetivo iguales a AcousticBeamforming.m
% (37 receptores en semicirculo de 3 m, haz a 115 grados).
c=343; p0=1.21; N_r=37; Radio=3; Recs=linspace(pi,0,N_r).'; tb=deg2rad(115);
[~,im]=min(abs(Recs-tb)); pm=zeros(N_r,1); pm(im-1:im+1)=1; B=pm==1; D=~B;
[xr,yr]=pol2cart(Recs,Radio*ones(N_r,1));
for f=[250 500 1000 2000 4000]
 k=2*pi*f/c; w=2*pi*f;
 for Nf_dx=[16 0.0215; 16 0.089]'
  Nf=Nf_dx(1); dx=Nf_dx(2); L=Nf*dx; M=((-L+dx)/2:dx:L/2).';
  r=sqrt((xr-M.').^2+yr.^2); H=exp(-1i*k*r)./(4*pi*r);
  Q=pinv(H)*pm; pr=H*Q;
  AC=10*log10(mean(abs(pr(B)).^2)/mean(abs(pr(D)).^2));
  err=norm(pr-pm)^2/norm(pm)^2;
  [~,ipk]=max(abs(pr)); 
  Qd=zeros(Nf,1)+1/Nf; % referencia: arreglo uniforme (delay-and-sum) dirigido al mismo angulo
  Qd=exp(-1i*k*M*cos(tb))/Nf; Qd=Qd*sqrt(mean(abs(pm(B)).^2)/mean(abs(H(B,:)*Qd).^2)); pd=H*Qd; ACd=10*log10(mean(abs(pd(B)).^2)/mean(abs(pd(D)).^2));
  E=10*log10(norm(Q)^2/norm(Qd)^2); Qt=(H'*H+1e-3*norm(H)^2*eye(Nf))\(H'*pm); pt=H*Qt; ACt=10*log10(mean(abs(pt(B)).^2)/mean(abs(pt(D)).^2)); Et=10*log10(norm(Qt)^2/norm(Qd)^2);
  printf('f=%4d Hz d=%.4f m (kd=%.2f): cond(H)=%9.2e |Q|/|Q_DS| esfuerzo=%+6.1f dB | contraste PM=%5.1f dB (DS=%5.1f dB) | error rel=%.3f | pico en %5.1f deg | Tikhonov(1e-3): contraste=%5.1f dB esfuerzo=%+6.1f dB\n', ...
     f, dx, k*dx, cond(H), E, AC, ACd, err, rad2deg(Recs(ipk)), ACt, Et);
 end
end
printf('Factor entre H (Green sin j*w*rho) y campo Pt (con j*w*rho*q): |j*w*rho| a 1 kHz = %.0f (%.1f dB)\n', 2*pi*1000*p0, 20*log10(2*pi*1000*p0));
printf('SPL mostrado = 20log10(|Pt|/p_ref) con p_ref=p0=%.2f (densidad); con p_ref=20e-6 el desplazamiento seria %+.1f dB\n', p0, 20*log10(p0/20e-6));

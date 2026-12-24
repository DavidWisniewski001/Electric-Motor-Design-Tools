function mk_plot_run(m,r)
% MK_PLOT_RUN  Torque, voltage, flux and air-gap field from mk_run.
t=(0:2*r.n)/(2*r.n)*360; f=@(x) [x -x x(:,1)]; g=@(x) [x x x(1)];
subplot(2,3,1); plot(t,g(r.T),'linewidth',1.5); xlabel('Electrical angle (deg)'); ylabel('Torque (Nm)'); title('Torque'); xlim([0 360]); yl=[min([0 r.T]) max([0 r.T])*1.15]; if diff(yl)>0, ylim(yl); end
subplot(2,3,2); plot(t,f(r.emf)','linewidth',1.3); xlabel('Electrical angle (deg)'); ylabel('V'); title('Induced voltage per phase'); xlim([0 360]);
subplot(2,3,3); plot(t,f(r.v)','linewidth',1.3); xlabel('Electrical angle (deg)'); ylabel('V'); title('Terminal voltage per phase'); xlim([0 360]);
subplot(2,3,4); a=r.gap_theta*180/pi; B=r.gap_B; n=round(numel(a)*min(1,4/m.poles)); plot(a(1:n),B(1:n),'linewidth',1.3); xlabel('Mechanical angle (deg)'); ylabel('T'); title('Air-gap flux density'); xlim([0 a(n)]);
subplot(2,3,5); x=[r.emf(1,:) -r.emf(1,:)]; X=abs(fft(x))/numel(x)*2; h=1:2:min(19,r.n-1); bar(h,X(h+1),'facecolor',[.3 .45 .7]); xlabel('Harmonic'); ylabel('V peak'); title('Induced voltage spectrum');
subplot(2,3,6); L=[r.Pcu r.Pprox r.Pfe r.Pmag]; bar(L,'facecolor',[.85 .45 .2]); set(gca,'xticklabel',{'Copper','AC','Iron','Magnet'}); ylabel('W'); title(sprintf('Losses, efficiency %.1f%%',100*r.eff));
end

function mk_plot_perf(q)
% MK_PLOT_PERF  Efficiency map with the torque limit, plus power and angle.
subplot(1,2,1); cla; hold on; Z=100*q.eff; pcolor(q.rpm,q.T,max(Z,70)); shading flat;
Z(isnan(Z))=0; [c,h]=contour(q.rpm,q.T,Z,[80 85 90 92 94 95 96 97 98],'linecolor',[.15 .15 .15]); clabel(c,h,'fontsize',8);
% hide everything above the torque limit
k=isfinite(q.Tmax); x=q.rpm(k); y=q.Tmax(k); tp=max(y)*1.1; patch([x fliplr(x)],[y 0*x+tp],'w','edgecolor','none');
plot(q.rpm,q.Tmax,'k-','linewidth',2); hold off; caxis([70 98]); colorbar; xlabel('Speed (rpm)'); ylabel('Torque (Nm)'); title(sprintf('Efficiency, peak %.1f%%',100*q.eff_peak)); ylim([0 max(q.Tmax)*1.08]); %#ok<CAXIS>
subplot(1,2,2); a=q.Pmax/1e3; plot(q.rpm,a,'linewidth',1.8); hold on; plot(q.rpm,q.gamma/90*max(a),'--','linewidth',1.4); hold off; xlabel('Speed (rpm)'); ylabel('Power (kW)'); title('Peak power and current advance'); legend({'Peak power','Advance (90 deg = full height)'},'location','southeast');
end

function mk_plot_winding(m)
% MK_PLOT_WINDING  Coil layout and winding-factor chart.
w=mk_winding(m); c=lines(w.phases); L='ABCDEFG';
subplot(2,1,1); cla; hold on;
for s=1:w.Q
  for k=1:2
    [mx,ph]=max(abs(w.W(:,s,k)));
    if mx==0, continue; end
    x=s-.5+(k-1.5)*.42;
    patch(x+[-.2 .2 .2 -.2],[0 0 1 1],c(ph,:),'edgecolor','none');
    sg='+'; if w.W(ph,s,k)<0, sg='-'; end
    if w.Q<=36, text(x,.5,[L(ph) sg],'horizontalalignment','center','fontsize',8,'color','w'); end
  end
end
xlim([0 w.Q]); ylim([-.1 1.1]); set(gca,'ytick',[]); xlabel('Slot');
title(sprintf('%d slots, %d poles, span %d: k_{w1} = %.3f, LCM %d, GCD %d',w.Q,w.P,w.span,w.kw1,w.lcm,w.gcd));
subplot(2,1,2); n=min(numel(w.nu),40); bar(w.nu(1:n),w.kwnu(1:n),'facecolor',[.3 .45 .7]);
hold on; bar(w.P/2,w.kw1,'facecolor',[.85 .33 .1]); hold off;
xlabel('Space harmonic (pole pairs), working harmonic in orange'); ylabel('Winding factor'); ylim([0 1.05]);
end

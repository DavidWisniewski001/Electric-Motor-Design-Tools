function mk_animate(m,file,n)
% MK_ANIMATE  Turning field as an animated GIF (needs a display or gnuplot).
if nargin<2, file='motor.gif'; end; if nargin<3, n=20; end
M=mk_mesh(m); p=m.poles/2; nc=M.colpole; a0=angle(M.w.C(1)); A=[]; ph=(0:m.phases-1)*2*pi/m.phases; Ip=sqrt(2)*m.I; g=m.gamma*pi/180; st=max(1,round(2*nc/n)); r=struct(); r.gapM=M; r.f=1; del=.08;
for j=0:floor(2*nc/st)-1
  k=j*st; te=p*(pi/p/2+k*M.colw)-a0+pi/2; i=-Ip*sin(g)*cos(te-ph)-Ip*cos(g)*sin(te-ph); [A,s]=mk_solve(m,M,k,i/m.paths,A); s.k=k; r.gapB=s; r.gapA=A; clf; mk_plot_field(m,r);
  t=[tempname() '.png']; print(t,'-dpng','-r90'); [im,mp]=imread(t); delete(t); 
  if isempty(mp)      % fixed 252-colour palette, same for every frame
    q=double(im)/255; q=round(q(:,:,1)*5)*42+round(q(:,:,2)*6)*6+round(q(:,:,3)*5); im=uint8(q); c=(0:251)'; mp=[floor(c/42)/5 floor(mod(c,42)/6)/6 mod(c,6)/5];
  end
  if j==0, imwrite(im,mp,file,'gif','DelayTime',del,'LoopCount',Inf); else, imwrite(im,mp,file,'gif','DelayTime',del,'WriteMode','append'); end
end
end

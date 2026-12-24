function r=mk_run(m,varargin)
% MK_RUN  Simulate one steady operating point over a full electrical cycle.
%   r = mk_run(m)                      sine current m.I, m.gamma at m.rpm
%   r = mk_run(m,'I',0)                no load (back-EMF, cogging)
%   r = mk_run(m,'steps',24)           rotor positions per half cycle
%   r = mk_run(m,'eddy',true)          magnet eddy currents solved in time
%   r = mk_run(m,'iabc',fun)           any waveform: fun(theta_e) -> phase amps
% gamma is the current advance in degrees: 0 = all torque current, positive
% weakens the magnets. Results: r.T torque waveform, r.lambda, r.emf, r.v,
% r.Tavg, r.ripple, r.P_* losses, r.eff, r.demag, r.Ld/Lq-ready dq fluxes.
o=struct('I',m.I,'gamma',m.gamma,'rpm',m.rpm,'steps',24,'eddy',false,'iabc',[],'Ms',[],'keep',false,'quiet',true);
for k=1:2:numel(varargin), if ~isfield(o,varargin{k}), error('mk_run: unknown option %s',varargin{k}); end; o.(varargin{k})=varargin{k+1}; end
if any(strcmp(m.rotor,{'srm','cage'})), error('mk_run: use mk_srm or mk_induction for this motor'); end
Ms=o.Ms; if isempty(Ms), Ms=mk_slices(m); end
nc=Ms{1}.colpole; dv=find(mod(nc,1:nc)==0); [~,i]=min(abs(nc./dv-o.steps)); st=dv(i); n=nc/st;
p=m.poles/2; nph=m.phases; pp=pi/p; w=Ms{1}.w; a0=angle(w.C(1)); ph=(0:nph-1)*2*pi/nph;
we=o.rpm/60*2*pi*p; dth=pi/n; dt=dth/max(we,1e-9); f=we/2/pi;
k=(0:n-1)*st; the=p*(pp/2+k*Ms{1}.colw)-a0+pi/2;
Ip=sqrt(2)*o.I; g=o.gamma*pi/180; id=-Ip*sin(g); iq=Ip*cos(g);
i=zeros(nph,n);
for j=1:n
  if isempty(o.iabc), i(:,j)=id*cos(the(j)-ph)-iq*sin(the(j)-ph); else, x=o.iabc(the(j)); i(:,j)=x(:); end
end
cu=mk_copper(m,Ms); r.lambda=zeros(nph,n); r.T=zeros(1,n);
r.Pfe_h=0; r.Pfe_e=0; r.Pfe_r=0; r.Pmag=0; r.Pprox=0; r.m_fe=0; r.m_mag=0; r.m_rfe=0; r.Bmax=struct('tooth',0,'yoke',0,'rotor',0,'gap1',0);
fe=mk_materials(m.steel); fr=mk_materials(m.rotor_steel); r.demag.Hmax=0; r.demag.frac=0; r.its=0; At=0; Ad=0;
if strcmp(m.wire,'round'), kx=16; else, kx=12; end
for q=1:numel(Ms)
  M=Ms{q}; Ne=numel(M.area); Bx=zeros(Ne,n); By=Bx; A=[]; V=M.L*M.t*M.mult; nmg=any(M.reg==4);
  im=find(M.reg==4); Am=zeros(numel(im),n); s=[];
  if nmg, pm=mk_materials(m.magnet,m.T_mag); [wm,Lm]=magdim(m,M,cu); sig=pm.sigma*Lm^2/(Lm^2+wm^2); end
  npass=1; warm=0; if o.eddy && nmg, npass=2; end
  Pm=zeros(1,n);
  for pass=1:npass, for j=1:n
    kk=k(j)+M.skewcol; ic=i(:,j)/m.paths;
    if pass==1, [A,s]=mk_solve(m,M,kk,ic,A);
    else
      % second pass steps in time, starting two steps early from a static field
      if j==1
        [A0,~]=mk_solve(m,M,k(n-1)-nc+M.skewcol,-i(:,n-1)/m.paths,[]); ed=struct('sig',sig,'dt',dt,'Aold',A0);
        [A0,~]=mk_solve(m,M,k(n)-nc+M.skewcol,-i(:,n)/m.paths,A0,ed); A=A0;
      end
      ed=struct('sig',sig,'dt',dt,'Aold',A); [A,s]=mk_solve(m,M,kk,ic,A,ed); Pm(j)=s.Pmag;
    end
    if pass==npass
      r.lambda(:,j)=r.lambda(:,j)+s.lambda/m.paths; r.T(j)=r.T(j)+s.T; Bx(:,j)=s.B(:,1); By(:,j)=s.B(:,2); r.its=r.its+s.it;
      if nmg, Am(:,j)=mean(A(s.cn(im,:)).*s.sn(im,:),2); end
    end
  end, end
  % ---- stator iron: field repeats with opposite sign after half a cycle ----
  e=find(M.reg==1); ar=M.area(e)*V*m.stack; r.m_fe=r.m_fe+sum(ar)*fe.rho;
  X=Bx(e,:); Y=By(e,:); d2=sum((X(:,[2:n 1]).*[ones(1,n-1) -1]-X).^2+(Y(:,[2:n 1]).*[ones(1,n-1) -1]-Y).^2,2)/n/dth^2; % per rad^2
  % hysteresis uses peak-to-peak field on the major and minor axes
  r.Pfe_h=r.Pfe_h+fe.rho*fe.kh*f*sum(ar.*axes2(X,Y)); r.Pfe_e=r.Pfe_e+fe.rho*fe.kc*f^2*2*sum(ar.*d2);
  bm=sqrt(max(X.^2+Y.^2,[],2)); zt=M.z(e); if any(zt==3), r.Bmax.tooth=max(r.Bmax.tooth,pct(bm(zt==3))); end; if any(zt==4), r.Bmax.yoke=max(r.Bmax.yoke,pct(bm(zt==4))); end
  % ---- rotor iron: only the ripple on top of the steady field ----
  e=find(M.reg==5); if ~isempty(e)
    ar=M.area(e)*V; X=Bx(e,:); Y=By(e,:); r.m_rfe=r.m_rfe+sum(ar)*fr.rho;
    d2=sum(diff(X,1,2).^2+diff(Y,1,2).^2,2)/max(n-1,1)/dth^2; X=X-mean(X,2); Y=Y-mean(Y,2);
    r.Pfe_r=r.Pfe_r+fr.rho*sum(ar.*(fr.kc*f^2*2*d2+fr.kh*2*w.Q/m.poles*f*axes2(X,Y))); r.Bmax.rotor=max(r.Bmax.rotor,pct(max(sqrt(Bx(e,:).^2+By(e,:).^2),[],2)));
  end
  % ---- magnets ----
  if nmg
    ar=M.area(im); r.m_mag=r.m_mag+sum(ar)*V*pm.rho; mu0=4e-7*pi;
    Hd=(bsxfun(@times,Bx(im,:),M.md(im,1))+bsxfun(@times,By(im,:),M.md(im,2))-pm.Br)/(mu0*pm.mur); Hw=max(-Hd,[],2);
    r.demag.Hmax=max(r.demag.Hmax,pct(Hw)); Ad=Ad+sum(ar(Hw>.95*pm.Hcj))*V; At=At+sum(ar)*V; r.demag.Hcj=pm.Hcj;
    if o.eddy, r.Pmag=r.Pmag+mean(Pm);
    else   % resistance-limited eddy currents from dA/dt, zero net current per piece
      E=-diff(Am,1,2)/dt; id_=M.mid(im); S=accumarray(id_,ar);
      for j=1:n-1, c=accumarray(id_,E(:,j).*ar)./max(S,eps); r.Pmag=r.Pmag+sig*V*sum((E(:,j)-c(id_)).^2.*ar)/(n-1); end
    end
  end
  % ---- extra copper loss from the slot field (proximity effect) ----
  e=find(M.reg==2); X=Bx(e,:); Y=By(e,:); if strcmp(m.wire,'pcb'), X=0*X; end
  d2=sum((X(:,[2:n 1]).*[ones(1,n-1) -1]-X).^2+(Y(:,[2:n 1]).*[ones(1,n-1) -1]-Y).^2,2)/n/dth^2*we^2;
  r.Pprox=r.Pprox+cu.sigma*cu.d^2/kx*min(cu.fill,1)*sum(M.area(e)*V.*d2);
  if q==ceil(numel(Ms)/2)
    r.gapB=s; r.gapM=M; r.gapB.k=k(n)+M.skewcol; r.gapA=A;
    [am,rad1]=gapwave(M,s); r.gap_theta=am; r.gap_B=rad1; r.Bmax.gap1=abs(2*mean(rad1.*exp(-1i*p*am)));
  end
end
if o.keep, r.Bx=Bx; r.By=By; end
if At>0, r.demag.frac=Ad/At; r.demag.margin=1-r.demag.Hmax/r.demag.Hcj; end
r.theta_e=the-the(1); r.the=the; r.i=i; r.f=f; r.rpm=o.rpm; r.n=n;
% ---- voltages: differentiate flux with the full-cycle Fourier series ----
lf=[r.lambda -r.lambda]; N=2*n; h=[0:n-1 0 -n+1:-1]; r.emf=real(ifft(fft(lf,[],2).*(1i*h*we),[],2)); r.emf=r.emf(:,1:n);
fi=[i -i]; di=real(ifft(fft(fi,[],2).*(1i*h*we),[],2)); r.v=cu.R*i+r.emf+cu.Lew*di(:,1:n);
C=cos(the-ph.'); Sn=sin(the-ph.'); r.lamd=2/nph*mean(sum(r.lambda.*C,1)); r.lamq=-2/nph*mean(sum(r.lambda.*Sn,1));
r.id=2/nph*mean(sum(i.*C,1)); r.iq=-2/nph*mean(sum(i.*Sn,1));
r.T_dq=nph/2*p*(r.lamd*r.iq-r.lamq*r.id); r.Tavg=mean(r.T); r.ripple=max(r.T)-min(r.T);
r.Vph1=abs(fft1(r.v)); r.emf1=abs(fft1(r.emf)); r.Irms=sqrt(mean(i(1,:).^2));
r.R=cu.R; r.cu=cu; r.Pcu=cu.R*sum(mean(i.^2,2)); r.Pfe=r.Pfe_h+r.Pfe_e+r.Pfe_r;
wm=o.rpm/60*2*pi; r.Pout=r.Tavg*wm-r.Pfe-r.Pmag; r.Ploss=r.Pcu+r.Pprox+r.Pfe+r.Pmag; r.Pin=r.Pout+r.Ploss;
if r.Pout>0, r.eff=r.Pout/r.Pin; else, r.eff=0; end
S1=r.Vph1*r.Irms*sqrt(2)*nph/2; r.pf=min(1,abs(r.Pin)/max(S1,1e-9));
r.mass=r.m_fe+r.m_rfe+r.m_mag+cu.mass; r.Kt=r.Tavg/max(r.Irms,1e-9); r.J=r.Irms/m.paths/cu.Ac*1e-6;
end

function a=axes2(X,Y)   % (peak-to-peak/2)^2 summed over both axes
a=max(abs(X),[],2).^2+max(abs(Y),[],2).^2;
end
function v=pct(x)       % 99th percentile, ignores single-corner spikes
x=sort(x(:)); v=x(max(1,ceil(.99*numel(x))));
end
function c=fft1(x)
n=size(x,2); c=mean([x(1,:) -x(1,:)].*exp(-1i*(0:2*n-1)*pi/n))*2;
end
function [wm,Lm]=magdim(m,M,cu)
im=M.reg==4; n=max(M.mid); hm=m.mag_h*1e-3; wm=sum(M.area(im))/n/hm; Lm=cu.La/max(1,m.mag_axial_seg);
end
function [th,B]=gapwave(M,s)
% radial flux density along mid-gap, resampled over the whole machine
gp=find(M.isgap & ~M.rot); il=M.il(gp,:); e=any(il==1,2); [t,i]=sort(M.tc(gp(e)));
x=s.Br(ismember(find(M.isgap),gp(e))); x=x(i); T=2*pi/M.t; N=720; u=((0:N-1)+.5)/N*T;
b=interp1([t(end)-T;t;t(1)+T],[M.per*x(end);x;M.per*x(1)],u); B=[]; th=[]; for k=0:M.t-1, B=[B M.per^k*b]; th=[th u+k*T]; end %#ok<AGROW>
end

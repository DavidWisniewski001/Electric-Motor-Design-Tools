function q=mk_perf(mp,varargin)
% MK_PERF  Torque-speed limits, efficiency map and best Id/Iq tables.
%   q = mk_perf(mp,'rpm',linspace(0,12000,40),'Imax',60,'Vdc',400)
% At every torque and speed it picks the Id/Iq pair with the least loss that
% respects the current and voltage limits, so field weakening is automatic.
o=struct('Imax',mp.Imax,'Vdc',mp.Vdc,'rpm',[],'nT',60); for k=1:2:numel(varargin), o.(varargin{k})=varargin{k+1}; end
if isempty(o.rpm), base=o.Vdc/sqrt(3)/max(hypot(mp.lam0,mp.lamq(end)),1e-9)/mp.p*60/2/pi; o.rpm=linspace(0,3*base,40); end
N=261; [ID,IQ]=ndgrid(linspace(mp.id(1),0,N),linspace(0,mp.iq(end),N));
ip=@(z) interp2(mp.iq,mp.id,z,IQ,ID,'spline'); ld=ip(mp.lamd); lq=ip(mp.lamq); P=mp.p; nph=mp.phases;
T=nph/2*P*(ld.*IQ-lq.*ID); Ph=max(0,ip(mp.Ph)); Pe=max(0,ip(mp.Pe)); Px=max(0,ip(mp.Px)); Im=hypot(ID,IQ); okI=Im<=sqrt(2)*o.Imax*1.0001;
Pcu=nph/2*mp.R*Im.^2; ld2=ld+mp.Lew*ID; lq2=lq+mp.Lew*IQ; Vlim=o.Vdc/sqrt(3); nr=numel(o.rpm);
q.rpm=o.rpm; q.Tmax=nan(1,nr); q.gamma=nan(1,nr); q.V=nan(1,nr); Tpk=max(T(okI)); q.T=linspace(0,Tpk,o.nT+1); q.T(1)=[];
q.eff=nan(o.nT,nr); q.loss=q.eff; q.id=q.eff; q.iq=q.eff; q.pf=q.eff;
for j=1:nr
  wm=o.rpm(j)/60*2*pi; we=wm*P; f=we/2/pi; vd=mp.R*ID-we*lq2; vq=mp.R*IQ+we*ld2; V=hypot(vd,vq); ok=okI & V<=Vlim;
  Pl=Pcu+Ph*f+(Pe+Px)*f^2; Fe=(Ph*f+Pe*f^2)/max(wm,1e-6); Tn=T-Fe; if ~any(ok(:)), continue; end
  X=Tn; X(~ok)=-inf; [q.Tmax(j),i]=max(X(:)); q.gamma(j)=atan2(-ID(i),IQ(i))*180/pi; q.V(j)=V(i);
  % walk each Id row to where torque equals the target
  for k=1:o.nT
    t=q.T(k); if t>q.Tmax(j), continue; end
    lo=Tn(:,1:end-1); hi=Tn(:,2:end); hit=(lo<=t)&(hi>t); [a,b]=find(hit); if isempty(a), continue; end
    s1=sub2ind([N N],a,b); s2=sub2ind([N N],a,b+1); x=(t-Tn(s1))./(Tn(s2)-Tn(s1)); L=Pl(s1)+x.*(Pl(s2)-Pl(s1)); v=V(s1)+x.*(V(s2)-V(s1)); c=Im(s1)+x.*(Im(s2)-Im(s1));
    L(v>Vlim|c>sqrt(2)*o.Imax*1.0001)=inf; [Lm,i]=min(L); if ~isfinite(Lm), continue; end
    q.loss(k,j)=Lm; q.eff(k,j)=t*wm/max(t*wm+Lm,1e-9); q.id(k,j)=ID(s1(i)); q.iq(k,j)=IQ(s1(i))+x(i)*(IQ(s2(i))-IQ(s1(i))); q.pf(k,j)=(t*wm+Lm)/max(nph/2*v(i)*c(i),1e-9);
  end
end
q.Pmax=q.Tmax.*q.rpm/60*2*pi; q.eff_peak=max(q.eff(:)); q.Imax=o.Imax; q.Vdc=o.Vdc;
end

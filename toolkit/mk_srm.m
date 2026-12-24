function r=mk_srm(m,varargin)
% MK_SRM  Switched reluctance motor: flux and torque curves, then a drive run.
%   r = mk_srm(m,'on',-24,'off',-7)
% Angles are mechanical degrees from the aligned position. r.lam(theta,i) and
% r.T(theta,i) are the static curves; r.Tavg is torque with current chopping
% at m.I (treated as the chopping level) and speed m.rpm.
if ~strcmp(m.rotor,'srm'), error('mk_srm needs rotor = srm'); end
o=struct('n',6,'pos',16,'on',[],'off',[]); for k=1:2:numel(varargin), o.(varargin{k})=varargin{k+1}; end
M=mk_mesh(m); nr=m.poles; pr=2*pi/nr; nc=M.colpole; ali=round((2*pi/m.slots-pr/2)/M.colw);
ks=unique(round(linspace(-nc/2,0,o.pos))); I=linspace(0,1.3*m.I,o.n); L=zeros(numel(ks),o.n); T=L;
for a=1:numel(ks), A=[]; for b=2:o.n
  ic=zeros(m.phases,1); ic(1)=I(b)/m.paths; [A,s]=mk_solve(m,M,ks(a)+ali,ic,A); L(a,b)=abs(s.lambda(1))/m.paths; T(a,b)=s.T; end, end
th=ks*M.colw; r.th=[th -fliplr(th(1:end-1))]; r.i=I; r.lam=[L;flipud(L(1:end-1,:))]; r.T=[T;-flipud(T(1:end-1,:))];
r.Lu=L(1,2)/I(2); r.La=L(end,2)/I(2); cu=mk_copper(m,{M}); r.R=cu.R;
if isempty(o.on), o.on=-180/nr*.95; end; if isempty(o.off), o.off=-180/nr*.35; end
% one phase over a rotor pole pitch, then overlap the phases
N=1500; w=m.rpm/60*2*pi; t=linspace(-pr/2,pr/2,N+1); t(end)=[]; h=pr/N/w; lam=0; ii=zeros(1,N); Ti=ii; ch=1; vv=ii;
for rep=1:2, for k=1:N
  lk=interp1(r.th,r.lam,t(k),'linear','extrap'); i=0; if lam>0, i=interp1(lk,I,lam,'linear','extrap'); end
  d=t(k)*180/pi; if d>=o.on && d<o.off, if i>m.I, ch=0; elseif i<.93*m.I, ch=1; end; v=m.Vdc*ch; else, v=-m.Vdc*(lam>0); ch=1; end
  lam=max(0,lam+h*(v-r.R*i)); ii(k)=i; vv(k)=v; Ti(k)=interp2(I,r.th,r.T,min(i,I(end)),t(k),'linear',0);
end, end
r.t=t*180/pi; r.iph=ii; r.Tph=Ti; r.Ttot=zeros(1,N); for j=0:m.phases-1, r.Ttot=r.Ttot+circshift(Ti,[0 round(j*N/m.phases)]); end
r.Tavg=mean(r.Ttot); r.ripple=max(r.Ttot)-min(r.Ttot); r.Irms=sqrt(mean(ii.^2)); r.Pcu=m.phases*r.R*r.Irms^2; r.Pmech=r.Tavg*w; r.on=o.on; r.off=o.off; r.M=M; r.cu=cu;
% energy per stroke from the i-lambda loop must equal the mechanical work
r.Welec=m.phases*mean((vv-r.R*ii).*ii);
end

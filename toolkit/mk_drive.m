function d=mk_drive(mp,varargin)
% MK_DRIVE  Motor + inverter + controller in the time domain.
%   d = mk_drive(mp,'mode','foc','T',5,'rpm',3000,'fsw',16e3)
% In sixstep mode the bus voltage is chosen to suit unless you give 'Vdc'.
% modes: 'foc' space-vector PWM with current control, 'hyst' current
% hysteresis, 'sixstep' 180-degree square wave, 'sine' ideal source.
% Inverter losses come from the device data in d.dev (see mk_device).
o=struct('mode','foc','T',[],'id',0,'iq',[],'rpm',1000,'fsw',16e3,'band',.05,'phase',90,'tend',[],'Vdc',mp.Vdc,'dev',mk_device('sic'));
for k=1:2:numel(varargin), if ~isfield(o,varargin{k}), error('mk_drive: unknown option %s',varargin{k}); end; o.(varargin{k})=varargin{k+1}; end
if mp.phases~=3, error('mk_drive is three-phase only'); end
p=mp.p; R=mp.R; Ld=mp.Ld+mp.Lew; Lq=mp.Lq+mp.Lew; lm=mp.lam0;
if isempty(o.iq), if isempty(o.T), o.iq=.5*sqrt(2)*mp.Imax; else
  tq=@(x) 1.5*p*(lm+(mp.Ld-mp.Lq)*o.id)*x; o.iq=o.T/tq(1); end, end
we=o.rpm/60*2*pi*p; Te=2*pi/max(we,1); if isempty(o.tend), o.tend=max(6*Te,6e-3); end
Ts=1/o.fsw; ns=40; h=Ts/ns; N=ceil(o.tend/h); bw=2*pi*o.fsw/15; kpd=Ld*bw; kpq=Lq*bw; ki=R*bw;
id=0; iq=0; xd=0; xq=0; S=zeros(3,N); I=zeros(3,N); th=0; TT=zeros(1,N); sw=[0;0;0]; dut=[.5;.5;.5]; V=zeros(3,N); ph=[0;2*pi/3;4*pi/3];
bandA=o.band*max(hypot(o.id,o.iq),1e-6);
if strcmp(o.mode,'sixstep')   % pick bus voltage and angle for the requested current
  vd=R*o.id-we*Lq*o.iq; vq=R*o.iq+we*(Ld*o.id+lm); if ~any(strcmp(varargin(1:2:end),'Vdc')), o.Vdc=hypot(vd,vq)*pi/2; end
  if ~any(strcmp(varargin(1:2:end),'phase')), o.phase=atan2(vq,vd)*180/pi; end
  id=o.id; iq=o.iq;
end
for k=1:N
  th=we*(k-1)*h; c=cos(th-ph); s=sin(th-ph); ii=c*id-s*iq;
  if strcmp(o.mode,'foc') || strcmp(o.mode,'sine')
    if mod(k-1,ns)==0
      ed=o.id-id; eq=o.iq-iq; vd=kpd*ed+xd-we*Lq*iq; vq=kpq*eq+xq+we*(Ld*id+lm); m=hypot(vd,vq); lim=o.Vdc/sqrt(3);
      if m>lim, vd=vd*lim/m; vq=vq*lim/m; else, xd=xd+ki*ed*Ts; xq=xq+ki*eq*Ts; end
      thm=th+we*Ts/2; va=cos(thm-ph)*vd-sin(thm-ph)*vq; va=va-(max(va)+min(va))/2; dut=min(1,max(0,.5+va/o.Vdc)); end
    if strcmp(o.mode,'sine'), va=c*vd-s*vq; vabc=va-mean(va); sw=dut;
    else, car=abs(2*mod(k-1,ns)/ns-1); sw=double(dut>car); vabc=o.Vdc*(sw-mean(sw)); end
  elseif strcmp(o.mode,'hyst')
    ref=c*o.id-s*o.iq; e=ref-ii; sw(e>bandA)=1; sw(e<-bandA)=0; vabc=o.Vdc*(sw-mean(sw));
  elseif strcmp(o.mode,'sixstep')
    sw=double(cos(th-ph+o.phase*pi/180)>0); vabc=o.Vdc*(sw-mean(sw));
  else, error('mk_drive: unknown mode %s',o.mode); end
  ud=2/3*sum(vabc.*c); uq=-2/3*sum(vabc.*s);
  % implicit step keeps small-inductance motors stable
  a=1+h*R/Ld; b=h*we*Lq/Ld; e=1+h*R/Lq; f=h*we*Ld/Lq; y1=id+h*ud/Ld; y2=iq+h*(uq-we*lm)/Lq; D=a*e+b*f; id=(e*y1+b*y2)/D; iq=(a*y2-f*y1)/D;
  S(:,k)=sw; I(:,k)=ii; V(:,k)=vabc; TT(k)=1.5*p*(lm*iq+(mp.Ld-mp.Lq)*id*iq);
end
d.t=(0:N-1)*h; d.i=I; d.s=S; d.v=V; d.T=TT; d.mode=o.mode; d.dev=o.dev; d.Vdc=o.Vdc;
nE=max(1,floor(o.tend/2/Te)); K=max(1,N-round(nE*Te/h)+1):N; if numel(K)>N, K=1:N; end
d.Tavg=mean(TT(K)); d.ripple=max(TT(K))-min(TT(K)); d.Irms=sqrt(mean(mean(I(:,K).^2,2)));
x=I(1,K); n=numel(x); r1=sqrt(mean(x.^2)); X=fft(x)/n*2; h1=abs(X(nE+1))/sqrt(2); d.THD=sqrt(max(0,r1^2-h1^2))/max(h1,1e-9);
% ---- inverter losses ----
v=o.dev; Pc=0; Ps=0; ne=0; for a=1:3
  i=I(a,K); s=S(a,K); up=s; pos=i>0; sg=max(up.*pos,(1-up).*(~pos)); ai=abs(i);   % current in switch vs diode
  Pc=Pc+mean(sg.*(v.V0*ai+v.Ron*ai.^2)+(1-sg).*(v.Vd*ai+v.Rd*ai.^2));
  if ~strcmp(o.mode,'sine'), e=find(diff(s)~=0); ne=ne+numel(e); Ps=Ps+sum(ai(e))*(v.Eon+v.Eoff+v.Err)/2/v.Iref*o.Vdc/v.Vref/(n*h); end
end
if strcmp(o.mode,'sine'), Ps=0; end
d.Pcond=Pc; d.Psw=Ps; d.Pinv=Pc+Ps; d.fsw_avg=ne/6/(n*h); d.Pmech=d.Tavg*o.rpm/60*2*pi; d.eff_inv=(d.Pmech+3*R*d.Irms^2)/(d.Pmech+3*R*d.Irms^2+d.Pinv);
end

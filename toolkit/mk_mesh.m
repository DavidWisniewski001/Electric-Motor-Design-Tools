function M = mk_mesh(m, R, L, skew, cts)
% MK_MESH  Conformal mesh of one periodic sector of the motor.
%   M = mk_mesh(m)             radial motor
%   M = mk_mesh(m, R, L)       axial motor: cylindrical cut at radius R (mm),
%                              radial thickness L (mm), unrolled flat
% The mesh is a structured grid that bends to follow slot and magnet edges.
% Stator and rotor meet on evenly spaced points at mid-gap, so the rotor turns
% by whole mesh steps and never needs re-meshing.
if nargin<4, skew=0; end
if nargin<5, cts=[]; end   % reuse another slice's column counts (3D export)
ax = strcmp(m.type,'axial'); mm=1e-3;
if ax
  if nargin<2, R=(m.Do+m.Di)/4; L=(m.Do-m.Di)/2; end
  if R<=0, error('bad slice radius'); end
else
  R=m.Dgap/2; if nargin<3 || isempty(L), L=m.L; end
end
w = mk_winding(m); if ~w.ok, error('mk_mesh: winding is %s', w.msg); end
Q=m.slots; P=m.poles; cage=strcmp(m.rotor,'cage'); relu=any(strcmp(m.rotor,{'srm','synrm','cage'}));
% ---- smallest repeating sector and its symmetry sign ----
g=gcd(Q,P); if cage, g=gcd(g,m.bars); end
S=sum(w.W,3); t=1; per=1;
for tt=g:-1:1
  if mod(g,tt), continue; end
  sh=Q/tt; Ss=circshift(S,[0 sh]);
  if max(abs(Ss(:)-S(:)))<1e-9, sg=1; elseif max(abs(Ss(:)+S(:)))<1e-9, sg=-1; else, continue; end
  if ~relu && sg~=(-1)^(P/tt), continue; end
  t=tt; per=sg; break;
end
Qs=Q/t; Ps=P/t; Bs=m.bars/t; alpha=2*pi/t; ps=2*pi/Q; pp=2*pi/P;
if cage, un=lcm(2*Qs,2*Bs); mn=max(20*Qs,20*Bs); else, un=lcm(2*Qs,2*Ps); mn=max(24*Qs,30*Ps); end
if any(strcmp(m.rotor,{'synrm','pmasr'})), mn=max(mn,90*Ps); end
if strcmp(m.rotor,'srm'), mn=max(80*Qs,120*Ps); end   % overlap corners carry the torque
if ~cage && Q/P<2.01, mn=max(mn,5*un); end
Ns=un*max(1,ceil(mn*m.mesh/un));
dl=@(n) max(1,round(n*sqrt(m.mesh)));
% ---- radii / heights ----
if strcmp(m.type,'outer'), sd=-1; s0=R+m.gap/2; elseif ax, sd=1; s0=0; else, sd=1; s0=R-m.gap/2; end
rad=@(d,sgn) ax*R+(1-ax)*(s0+sgn*d);          % radius at depth d from mid-gap
ang=@(wd,r) ax*wd/(2*r)+(1-ax)*asin(min(1,wd/(2*r))); % half angle of a width
half=ax && ~strcmp(m.topology,'SR'); M.mult=1+half;
sn=false; rn=false; sh=m.slot_h; sy=m.yoke_h; tip=m.tip_h; hm=m.mag_h; ry=m.rotor_yoke;
if half
  if strcmp(m.topology,'RSR')
    if m.yokeless, sh=sh/2; sy=0; sn=true; else, sy=sy/2; end
  else
    if m.yokeless, hm=hm/2; ry=0; rn=true; else, ry=ry/2; end
  end
end
if m.yokeless && ~half, error('yokeless needs topology RSR or SRS'); end
% ================= stator lines =================
g2=m.gap/2; np=Ns/Qs; nh=np/2;
switch m.slot_shape
  case 'tooth', hsf=@(r) ps/2-ang(m.tooth_w,r);
  case 'slot',  hsf=@(r) ang(m.slot_w,r);
  case 'wedge', hsf=@(r) m.slot_frac*ps/2;
end
d=[]; zone=[]; % zone: 1 gap, 2 tip, 3 slot, 4 yoke
[d,zone]=addl(0,[],g2,dl(2),1); D0=d(end);
if tip>0, [d,zone]=addl(d,zone,tip,dl(2),2); end
if sh-tip<=0, error('slot_h must be larger than tip_h'); end
[d,zone]=addl(d,zone,sh-tip,dl(8),3);
if sy>0, [d,zone]=addl(d,zone,sy,dl(5),4); end
rs=rad(D0+tip,sd); hs0=hsf(rs);
if hs0<=0 || hs0>=ps/2, error('mk_mesh: stator teeth and slots do not fit (check tooth_w / slot_w)'); end
hof=@(r) min(max(ang(m.slot_open,r),0),0.9*hsf(r));
useo = tip>0 && m.slot_open>0;
if useo
  a=hof(rad(D0,sd)); n3=max(2,round(nh*a/(ps/2))); n1=max(2,round(nh*(ps/2-hs0)/(ps/2)));
  n2=nh-n1-n3; if n2<1, n2=1; n1=nh-n2-n3; end; cnt=[n3 n2 n1];
else
  n1=max(2,round(nh*(ps/2-hs0)/(ps/2))); cnt=[nh-n1 n1];
end
if ~isempty(cts), cnt=cts.s; end
M.cts.s=cnt;
if any(cnt<1), error('mk_mesh: raise m.mesh, slot features too small'); end
uni=(0:Ns)*alpha/Ns; ns=numel(d); TH=zeros(ns,Ns+1);
for i=1:ns
  r=rad(d(i),sd); if r<=0, error('mk_mesh: stator too deep for its radius'); end
  rr=rad(min(d(i),D0+sh),sd); h=hsf(rad(max(D0+tip,min(d(i),D0+sh)),sd));
  if h<=0||h>=ps/2, error('mk_mesh: slot closes up at depth %.1f mm; reduce slot_h or tooth_w',d(i)-D0); end
  if useo, bp=[0 min(hof(max(rr,1e-6)),.95*h) h ps/2]; else, bp=[0 h ps/2]; end
  th=cols(bp,cnt,Qs,ps);
  if d(i)<D0-1e-12, f=d(i)/D0; th=f*th+(1-f)*uni; end
  TH(i,:)=th;
end
[ci,li]=ndgrid(1:Ns,1:ns-1);
u=mod(ci-1,np)+1; hc=abs(u-nh-.5)+.5;           % 1..nh, from slot centre outwards
sidx=floor((ci-1)/np)+1; side=1+(u>nh); z=zone(li);
if useo, op=hc<=cnt(1); ins=hc<=cnt(1)+cnt(2); else, op=hc<=cnt(1); ins=op; end
if m.stator_core, core=1; else, core=3; end
reg=3*ones(size(z)); reg(z==2 & ~op)=core; reg(z==3 & ~ins)=core; reg(z==4)=core;
isS=(z==3 & ins); reg(isS)=2;
if w.span>1 && m.layers==2           % distributed: two layers stacked radially
  mid=(D0+tip+D0+sh)/2; dm=(d(1:end-1)+d(2:end))/2; side=1+(reshape(dm(li),size(li))<mid);
end
G=quads(d*sd,TH,ax,R,s0); ne=2*numel(reg); dup=@(v) reshape([v(:)';v(:)'],[],1);
St=G; St.reg=dup(reg); St.slot=dup(sidx.*isS); St.side=dup(side.*isS); St.z=dup(z);
% ================= rotor lines =================
if cage, un=Bs; pu=2*pi/m.bars; else, un=Ps; pu=pp; end
nq=Ns/un; nh=nq/2; am=m.mag_arc*pp/2;
if ax && ~strcmp(m.mag_shape,'sector') && any(strcmp(m.rotor,{'spm'}))
  if strcmp(m.mag_shape,'rect'), am=m.mag_w/2/R;
  else, x=(m.mag_w/2)^2-(R-(m.Do+m.Di)/4)^2; am=sqrt(max(x,1e-4*m.mag_w^2))/R; end
  if am>=pp/2, error('mk_mesh: magnets overlap at R = %.1f mm',R); end
end
[d,zone]=addl(0,[],g2,dl(2),1); air=3; mag=4; if m.rotor_core, fe=5; else, fe=3; end
switch m.rotor
  case 'spm'
    [d,zone]=addl(d,zone,hm,dl(5),2); if ry>0, [d,zone]=addl(d,zone,ry,dl(4),3); end
    if am<pp/2-1e-9, bp=[0 am pp/2]; else, bp=[0 pp/2]; end
    tab=[air air;mag air;fe fe];
  case 'halbach'
    [d,zone]=addl(d,zone,hm,dl(6),2); if ry>0, [d,zone]=addl(d,zone,ry,dl(4),3); end
    bp=[0 pp/2]; tab=[air air;mag mag;fe fe];
  case 'ipm'
    [d,zone]=addl(d,zone,m.bridge,dl(3),2); [d,zone]=addl(d,zone,hm,dl(4),3); [d,zone]=addl(d,zone,ry,dl(5),4);
    bp=[0 am min(am+m.barrier*pp,.97*pp/2) pp/2]; tab=[air air air;5 5 5;mag air 5;5 5 5];
  case 'spoke'
    [d,zone]=addl(d,zone,hm,dl(9),2); [d,zone]=addl(d,zone,ry,dl(3),3);
    am=pp/2*(1-m.mag_arc); bp=[0 am pp/2]; tab=[air air;5 mag;air air];
  case 'srm'
    [d,zone]=addl(d,zone,hm,dl(7),2); [d,zone]=addl(d,zone,ry,dl(5),3);
    bp=[0 am pp/2]; tab=[air air;5 air;5 5];
  case {'synrm','pmasr'}
    [d,zone]=addl(d,zone,hm,dl(34),2); bp=[0 pp/2]; tab=[air air;5 5];
  case 'cage'
    [d,zone]=addl(d,zone,m.bar_tip,dl(2),2); [d,zone]=addl(d,zone,m.bar_h,dl(9),3); [d,zone]=addl(d,zone,ry,dl(5),4);
    tab=[];
  otherwise, error('mk_mesh: unknown rotor "%s"', m.rotor);
end
D0r=g2; nr=numel(d);
if cage
  hb=@(r) asin(min(1,m.bar_w/(2*r))); ho=@(r) min(asin(m.bar_open/(2*r)),.8*hb(r));
  a=ho(rad(D0r,-sd)); n3=max(1,round(nh*a/(pu/2))); n1=max(2,round(nh*(pu/2-hb(rad(D0r+m.bar_tip,-sd)))/(pu/2)));
  cnt=[n3 nh-n1-n3 n1];
else
  k=numel(bp)-1; cnt=max(1,round(nh*diff(bp)/(pp/2))); [~,im]=max(cnt); cnt(im)=nh-sum(cnt)+cnt(im);
end
if ~isempty(cts), cnt=cts.r; end
M.cts.r=cnt;
if any(cnt<1), error('mk_mesh: raise m.mesh, rotor features too small'); end
TH=zeros(nr,Ns+1);
for i=1:nr
  r=rad(d(i),-sd); if r<=0, error('mk_mesh: rotor too deep for its radius'); end
  if cage
    rr=rad(min(d(i),D0r+m.bar_tip+m.bar_h),-sd); if hb(rr)>=pu/2, error('mk_mesh: rotor bars overlap'); end
    bpi=[0 ho(rr) hb(rr) pu/2];
  else, bpi=bp; end
  th=cols(bpi,cnt,un,pu);
  if d(i)<D0r-1e-12, f=d(i)/D0r; th=f*th+(1-f)*uni; end
  TH(i,:)=th;
end
[ci,li]=ndgrid(1:Ns,1:nr-1); u=mod(ci-1,nq)+1; hc=abs(u-nh-.5)+.5; k=floor((ci-1)/nq)+1; z=zone(li);
cc=cumsum(cnt); cz=1+(hc>cc(1)); if numel(cc)>2, cz=cz+(hc>cc(2)); end
G=quads(-d*sd,TH,ax,R,s0); pole=dup(k); sg=1-2*mod(pole-1,2); usgn=dup(sign(u-nh-.5));
if cage
  reg=air*ones(size(z)); reg((z==2 & cz>1)|(z==3 & cz>2)|z==4)=5; reg(z==3 & cz<=2)=6; reg=dup(reg);
  G.bar=dup(k).*(reg==6);
else
  reg=dup(reshape(tab(sub2ind(size(tab),z(:),min(cz(:),size(tab,2)))),size(z)));
  G.bar=zeros(ne2(reg),1);
end
thc=G.tc; phi=thc-(pole-.5)*pp;              % angle from this pole's axis
er=[cos(thc) sin(thc)]; et=[-sin(thc) cos(thc)]; if ax, er=[0*thc 0*thc+1]; et=[0*thc-1 0*thc]; end
md=zeros(numel(reg),2);
switch m.rotor
  case {'spm','ipm'}
    md=er; if strcmp(m.mag_dir,'parallel')&&~ax, md=[cos(thc-phi) sin(thc-phi)]; end
  case 'halbach'
    ns1=m.halbach_seg; ph=round(phi/(pp/ns1))*pi/ns1;        % electrical angle of this piece
    md=[er(:,1).*cos(ph)-sd*et(:,1).*sin(ph) er(:,2).*cos(ph)-sd*et(:,2).*sin(ph)];
  case 'spoke', md=[-usgn.*et(:,1) -usgn.*et(:,2)];
  case {'synrm','pmasr'}
    Rr=s0-g2; rc=G.rc; c0=Rr/cos(pp/2); x=c0-rc.*cos(phi); y=rc.*sin(phi); rho=sqrt(x.^2+y.^2);
    rmx=Rr*tan(pp/2)*.97; rmn=c0-Rr+m.bridge*4; n=m.barriers; q=(rmx-rmn)/n;
    fz=mod(rho-rmn,q)/q; b=rho>rmn & rho<rmx & fz>(1-m.insul) & rc<Rr-m.bridge & reg==5;
    if strcmp(m.rotor,'pmasr'), reg(b)=mag; else, reg(b)=air; end
    a=atan2(y,x)-(pole-.5)*0; tp=(pole-.5)*pp; ux=x./rho; uy=-y./rho; % towards the arc centre
    md=[ux.*cos(tp)-uy.*sin(tp) ux.*sin(tp)+uy.*cos(tp)];
end
G.reg=reg; G.md=[md(:,1).*sg md(:,2).*sg]; G.pole=pole; G.z=dup(z); G.phi=phi;
% magnet pieces for eddy-current loss
ms=max(1,m.mag_seg); G.mid=zeros(numel(reg),1); im=(reg==4);
if any(im)
  if strcmp(m.rotor,'halbach'), ns1=m.halbach_seg*ms; id=round(phi/(pp/ns1)); gl=(pole-1)*ns1+id; gl=mod(gl,ns1*Ps); G.mid(im)=gl(im)+1;
  elseif strcmp(m.rotor,'spoke'), gl=mod(pole-1+(usgn>0),Ps); G.mid(im)=gl(im)+1;
  else, x=min(ms-1,max(0,floor((phi/am+1)/2*ms))); if strcmp(m.rotor,'pmasr'), x=0*x; end
    gl=(pole-1)*ms+x; G.mid(im)=gl(im)+1; end
end
% ================= assemble =================
M.ax=ax; M.R=R*mm; M.L=L*mm; M.t=t; M.per=per; M.Ns=Ns; M.nr=nr; M.ns=ns; M.dir=sd;
M.Qs=Qs; M.Ps=Ps; M.p=P/2; M.colw=alpha/Ns; M.colpole=nq*un/Ps; M.w=w; M.gap=m.gap*mm;
nR=2*(nr-1)*Ns; M.nR=nR; M.rot=[true(nR,1);false(numel(St.reg),1)];
f0=@(n) zeros(n,1); nS=numel(St.reg);
M.reg=[reg;St.reg]; M.slot=[f0(nR);St.slot]; M.side=[f0(nR);St.side]; M.md=[G.md;zeros(nS,2)];
M.bar=[G.bar;f0(nS)]; M.mid=[G.mid;f0(nS)]; M.z=[G.z;St.z];
M.x=[G.x;St.x]*mm; M.y=[G.y;St.y]*mm; M.tc=[G.tc;St.tc]; M.rc=[G.rc;St.rc]*mm;
M.il=[G.il;St.il]; M.ic=[G.ic;St.ic];
dA=.5*((M.x(:,2)-M.x(:,1)).*(M.y(:,3)-M.y(:,1))-(M.x(:,3)-M.x(:,1)).*(M.y(:,2)-M.y(:,1)));
M.gx=[M.y(:,2)-M.y(:,3) M.y(:,3)-M.y(:,1) M.y(:,1)-M.y(:,2)]./(2*[dA dA dA]);
M.gy=[M.x(:,3)-M.x(:,2) M.x(:,1)-M.x(:,3) M.x(:,2)-M.x(:,1)]./(2*[dA dA dA]);
M.area=abs(dA); if min(M.area)<=0, error('mk_mesh: degenerate elements'); end
M.isgap=M.z==1; M.er=er2(M,ax); M.Afe=sum(M.area);
% unknowns: rotor lines 2..nr, then stator lines 1..ns (line 1 = shared mid-gap line)
M.ndof=((nr-1)+ns)*Ns; fr=true(M.ndof,1);
if ~rn, fr((nr-2)*Ns+(1:Ns))=false; end
if ~sn, fr(M.ndof-Ns+(1:Ns))=false; end
if rn && sn, fr(M.ndof)=false; end
M.free=fr; M.skewcol=round(skew*pi/180/M.colw);
M.Aside=zeros(Qs,2); for s=1:Qs, for k=1:2, M.Aside(s,k)=sum(M.area(M.slot==s&M.side==k)); end, end
end

function n=ne2(v), n=numel(v); end
function e=er2(M,ax)
if ax, e=[0*M.tc 0*M.tc+1]; else, e=[cos(M.tc) sin(M.tc)]; end
end
function [d,z]=addl(d,z,h,n,id)
d=[d d(end)+h*(1:n)/n]; z=[z id*ones(1,n)];
end
function th=cols(bp,n,units,pitch)
h=0; for s=1:numel(n), x=linspace(bp(s),bp(s+1),n(s)+1); h=[h x(2:end)]; end %#ok<AGROW>
u=[-fliplr(h(2:end)) h]; th=zeros(1,units*(numel(u)-1)+1);
for j=1:units, th((j-1)*(numel(u)-1)+(1:numel(u)))=u+(j-.5)*pitch; end
end
function G=quads(d,TH,ax,R,s0)
% two triangles per cell, diagonals alternating; il/ic = line and column of each corner
nl=size(TH,1); N=size(TH,2)-1; [c,l]=ndgrid(1:N,1:nl-1); c=c(:)'; l=l(:)'; odd=mod(c+l,2)==1;
a1=[l;l;l+1]; b1=[c;c+1;c+1]; a2=[l;l+1;l+1]; b2=[c;c+1;c];
A1=[l;l;l+1]; B1=[c;c+1;c]; A2=[l;l+1;l+1]; B2=[c+1;c+1;c];
a1(:,odd)=A1(:,odd); b1(:,odd)=B1(:,odd); a2(:,odd)=A2(:,odd); b2(:,odd)=B2(:,odd);
G.il=reshape([a1;a2],3,[])'; G.ic=reshape([b1;b2],3,[])';
th=TH(sub2ind(size(TH),G.il,G.ic)); s=s0+d(G.il); s=reshape(s,size(th));
if ax, G.x=-R*th; G.y=s; G.rc=R*ones(size(th,1),1); else, G.x=s.*cos(th); G.y=s.*sin(th); G.rc=mean(s,2); end
G.tc=mean(th,2);
end

function [A,s]=mk_solve(m,M,k,ic,A,ed)
% MK_SOLVE  Nonlinear magnetic field with the rotor turned k mesh columns.
%   [A,s]=mk_solve(m,M,k,icoil,A0)
%   icoil : instantaneous current in each phase's coil (A)
%   s.B (Tesla, [x y] per element), s.lambda per phase, s.T torque (whole motor)
% ed (optional) adds eddy currents in the magnets for time stepping.
mu0=4e-7*pi; [cn,sn]=mk_conn(M,k); n=M.ndof;
if nargin<5 || isempty(A), A=zeros(n,1); end
if nargin<6, ed=[]; end
Ne=numel(M.area); reg=M.reg; nu=ones(Ne,1)/mu0; dn=zeros(Ne,1);
f=zeros(Ne,3); mg=reg==4;
if any(mg)
  pm=mk_materials(m.magnet,m.T_mag); nm=1/(mu0*pm.mur); nu(mg)=nm;
  b=pm.Br*nm*M.md(mg,:); ar=M.area(mg);
  f(mg,:)=([b(:,1) b(:,1) b(:,1)].*M.gy(mg,:)-[b(:,2) b(:,2) b(:,2)].*M.gx(mg,:)).*[ar ar ar];
end
J=zeros(Ne,1); sl=find(reg==2);
if any(ic)
  NI=m.turns*squeeze(sum(bsxfun(@times,M.w.W,ic(:)),1)); NI=reshape(NI,[],2);
  ix=M.slot(sl)+(M.side(sl)-1)*M.Qs; tmp=NI(1:M.Qs,:)./max(M.Aside,eps); J(sl)=tmp(ix);
  f(sl,:)=f(sl,:)+repmat(J(sl).*M.area(sl)/3,1,3);
end
F=accumarray(cn(:),f(:).*sn(:),[n 1]); fr=find(M.free);
I=cn(:,[1 1 1 2 2 2 3 3 3]); Jx=cn(:,[1 2 3 1 2 3 1 2 3]); SS=sn(:,[1 1 1 2 2 2 3 3 3]).*sn(:,[1 2 3 1 2 3 1 2 3]);
G=(M.gx(:,[1 1 1 2 2 2 3 3 3]).*M.gx(:,[1 2 3 1 2 3 1 2 3])+M.gy(:,[1 1 1 2 2 2 3 3 3]).*M.gy(:,[1 2 3 1 2 3 1 2 3])).*SS;
fs=find(reg==1); fo=find(reg==5); K2=[]; nmag=0; Kc=[];
if ~isempty(ed)              % sigma*dA/dt with zero net current in every magnet piece
  e=find(mg); sg=ed.sig*M.area(e); nmag=max(M.mid);
  mc=repmat(sg/12,1,9).*repmat([2 1 1 1 2 1 1 1 2],numel(e),1).*SS(e,:);
  K2=sparse(I(e,:),Jx(e,:),mc,n,n)/ed.dt;
  Qm=sparse(cn(e,:),repmat(M.mid(e),1,3),repmat(sg/3,1,3).*sn(e,:),n,nmag);
  Sm=accumarray(M.mid(e),sg,[nmag 1]); Kc=Qm; F=F+K2*ed.Aold; g0=(Qm'*ed.Aold)/ed.dt; u=zeros(nmag,1);
end
rp=inf; st=1; dA=zeros(n,1); it=0; refn=[];
while true
  Ae=A(cn).*sn; Bx=sum(Ae.*M.gy,2); By=-sum(Ae.*M.gx,2); B2=Bx.^2+By.^2;
  if ~isempty(fs), [nu(fs),dn(fs)]=mk_nu(m.steel,B2(fs)); end
  if ~isempty(fo), [nu(fo),dn(fo)]=mk_nu(m.rotor_steel,B2(fo)); end
  an=nu.*M.area; ci=[M.gx(:,1).*(-By)+M.gy(:,1).*Bx M.gx(:,2).*(-By)+M.gy(:,2).*Bx M.gx(:,3).*(-By)+M.gy(:,3).*Bx];
  re=ci.*[an an an]; res=F-accumarray(cn(:),re(:).*sn(:),[n 1]);
  if ~isempty(ed), res=res-K2*A+Kc*u; end
  if isempty(refn), refn=max([norm(F(fr)) norm(res(fr)) 1e-9]); end
  rn=norm(res(fr))/refn;
  if rn>rp*1.0001 && st>0.06 && it>0, st=st/2; A=A-dA*st; if ~isempty(ed), u=u-du*st; end; continue; end
  if rn<1e-7 || it>=40, break; end
  if it>0 && rn>0.999*rp && rn<1e-5, break; end
  rp=rn; it=it+1; st=1; cs=ci.*sn; q=2*dn.*M.area;
  V=G.*repmat(an,1,9)+cs(:,[1 1 1 2 2 2 3 3 3]).*cs(:,[1 2 3 1 2 3 1 2 3]).*repmat(q,1,9);
  K=sparse(I(:),Jx(:),V(:),n,n);
  if isempty(ed)
    dA(fr)=K(fr,fr)\res(fr);
  else
    K=K+K2; rc=-(g0-(Kc'*A)/ed.dt+Sm.*u); Z=[K(fr,fr) -Kc(fr,:);-Kc(fr,:)' ed.dt*spdiags(Sm,0,nmag,nmag)];
    x=Z\[res(fr);ed.dt*rc]; dA(fr)=x(1:numel(fr)); du=x(numel(fr)+1:end); u=u+du;
  end
  A=A+dA;
end
s.it=it; s.res=rn; s.B=[Bx By]; s.B2=B2; s.J=J; s.nu=nu; s.cn=cn; s.sn=sn;
if rn>1e-3, warning('mk_solve: field did not fully converge (residual %.1e)',rn); end
% flux linkage of each phase, series total over the whole machine
Am=zeros(M.Qs,2); av=mean(Ae(sl,:),2).*M.area(sl);
if ~isempty(sl), Am=accumarray([M.slot(sl) M.side(sl)],av,[M.Qs 2])./max(M.Aside,eps); end
lam=zeros(M.w.phases,1); for j=1:M.w.phases, lam(j)=sum(sum(reshape(M.w.W(j,1:M.Qs,:),M.Qs,2).*Am)); end
s.lambda=lam*m.turns*M.L*M.t*M.mult*m.k3d;
% torque: Maxwell stress averaged through the whole air gap (Arkkio)
gp=M.isgap; e=M.er(gp,:); Br=Bx(gp).*e(:,1)+By(gp).*e(:,2); Bt=-Bx(gp).*e(:,2)+By(gp).*e(:,1);
s.T=M.dir*M.t*M.mult*m.k3d*M.L/(mu0*M.gap)*sum(M.rc(gp).*Br.*Bt.*M.area(gp));
s.Br=Br; s.Bt=Bt;
if ~isempty(ed)
  e=find(mg); Ao=ed.Aold(cn).*sn; Je=ed.sig*(-(mean(Ae(e,:),2)-mean(Ao(e,:),2))/ed.dt+u(M.mid(e)));
  s.Jmag=zeros(Ne,1); s.Jmag(e)=Je; s.Pmag=sum(Je.^2.*M.area(e))/ed.sig*M.L*M.t*M.mult;
end
end

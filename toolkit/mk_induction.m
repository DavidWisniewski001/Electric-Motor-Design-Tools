function r=mk_induction(m,slips)
% MK_INDUCTION  Squirrel-cage motor from the field solution, voltage fed.
%   r = mk_induction(m)             slip sweep at m.Vph (rms), m.freq
%   r = mk_induction(m,[.02 .05])   chosen slips
% Time-harmonic model: skin effect in the bars is solved directly, saturation
% uses an effective reluctivity calibrated to the nonlinear solver, slot harmonics in the rotor are left out.
if ~strcmp(m.rotor,'cage'), error('mk_induction needs rotor = cage'); end
if nargin<2, slips=[.005 .01 .02 .03 .05 .08 .12 .2 .35 .6 1]; end
mu0=4e-7*pi; M=mk_mesh(m); cu=mk_copper(m,{M}); w0=2*pi*m.freq; p=M.p; n=M.ndof; [cn,sn]=mk_conn(M,0);
I9=cn(:,[1 1 1 2 2 2 3 3 3]); J9=cn(:,[1 2 3 1 2 3 1 2 3]); SS=sn(:,[1 1 1 2 2 2 3 3 3]).*sn(:,[1 2 3 1 2 3 1 2 3]);
G=(M.gx(:,[1 1 1 2 2 2 3 3 3]).*M.gx(:,[1 2 3 1 2 3 1 2 3])+M.gy(:,[1 1 1 2 2 2 3 3 3]).*M.gy(:,[1 2 3 1 2 3 1 2 3])).*SS;
bar=find(M.bar>0); bm=mk_materials(m.bar_mat,m.T_cu); Ab=sum(M.area(bar))/M.Ps*0+sum(M.area(bar))*M.t/m.bars;
Rr=(m.Dgap/2-m.gap-m.bar_tip-m.bar_h/2)*1e-3; Rbar=M.L/(bm.sigma*Ab); Rring=2*pi*Rr/m.bars/(bm.sigma*m.ring_area*1e-6);
kr=Rbar/(Rbar+Rring/(2*sin(pi*p/m.bars)^2)); sig=bm.sigma*kr;   % end rings folded into the bar resistance
sg=sig*M.area(bar); Mc=sparse(I9(bar,:),J9(bar,:),repmat(sg/12,1,9).*repmat([2 1 1 1 2 1 1 1 2],numel(bar),1).*SS(bar,:),n,n);
sl=find(M.reg==2); ix=M.slot(sl)+(M.side(sl)-1)*M.Qs; fr=find(M.free); nph=m.phases; ia=exp(-1i*(0:nph-1)*2*pi/nph);
NI=m.turns/m.paths*reshape(sum(bsxfun(@times,M.w.W,ia(:)),1),[],2); D=NI(1:M.Qs,:)./M.Aside; f=repmat(D(ix).*M.area(sl)/3,1,3).*sn(sl,:);
F=accumarray(reshape(cn(sl,:),[],1),f(:),[n 1]); nu=ones(numel(M.area),1)/mu0; fs=find(M.reg==1); fo=find(M.reg==5); nu([fs;fo])=1/(3000*mu0);
Vp=m.Vph*sqrt(2);
% ---- no-load current from the full nonlinear solver, used to calibrate saturation ----
r.I0=noload(m,M,cu,w0,Vp); nu0=nu; user=slips; lo=.15; hi=1; beta=.6;
for cal=1:8, if cal<8, slips=1e-6; else, slips=user; end
r.slip=slips; r.rpm=(1-slips)*60*m.freq/p; Ip=1; fe=mk_materials(m.steel);
for q=1:numel(slips)
  s=slips(q);
  for it=1:80
    V=G.*repmat(nu.*M.area,1,9); K=sparse(I9(:),J9(:),V(:),n,n)+1i*w0*s*Mc; A=zeros(n,1); A(fr)=K(fr,fr)\F(fr);
    Ae=A(cn).*sn; av=mean(Ae(sl,:),2).*M.area(sl); Am=accumarray([M.slot(sl) M.side(sl)],av,[M.Qs 2])./M.Aside;
    lam=sum(sum(reshape(M.w.W(1,1:M.Qs,:),M.Qs,2).*Am))*m.turns*M.L*M.t/m.paths;
    Z=cu.R+1i*w0*(cu.Lew+lam); In=Vp/Z; Bx=sum(Ae.*M.gy,2)*In; By=-sum(Ae.*M.gx,2)*In;
    % effective reluctivity at a fraction beta of the peak field (beta is calibrated)
    B2=abs(Bx).^2+abs(By).^2; ell=min(1,abs(imag(conj(Bx).*By))*2./max(B2,1e-12)); mj=B2.*(1+sqrt(1-ell.^2))/2; b2=min(beta*mj,8.9);
    nn=nu; nn(fs)=mk_nu(m.steel,b2(fs)); nn(fo)=mk_nu(m.rotor_steel,b2(fo));
    er=abs(In-Ip)/abs(In); Ip=In; dl=log(nn./nu); fl=1+0*dl; if it>1, fl(dl.*dlo<0)=.5; end; if it==1, dm=.5+0*dl; end
    dm=max(.05,min(.7,dm.*(1.15*(fl==1)+.5*(fl<1)))); dlo=dl; nu=nu.*exp(dm.*dl); df=sqrt(sum(dl.^2.*M.area.*b2)/sum(M.area.*b2)); if er<5e-4 && df<.01 && it>4, break; end
  end
  gp=M.isgap; e=M.er(gp,:); Br=Bx(gp).*e(:,1)+By(gp).*e(:,2); Bt=-Bx(gp).*e(:,2)+By(gp).*e(:,1);
  T=M.dir*M.t*M.L/(mu0*M.gap)*sum(M.rc(gp).*real(Br.*conj(Bt))/2.*M.area(gp));
  Jb=-1i*w0*s*sig*mean(Ae(bar,:),2)*In; r.I(q)=abs(In)/sqrt(2); r.T(q)=T; r.pf(q)=cos(angle(Z)); r.Pr(q)=sum(abs(Jb).^2/2.*M.area(bar))/sig*M.L*M.t;
  r.Pcu(q)=nph*cu.R*r.I(q)^2; ar=M.area(fs)*M.L*M.t*m.stack*fe.rho; r.Pfe(q)=sum(ar.*(fe.kh*m.freq+fe.kc*m.freq^2).*(abs(Bx(fs)).^2+abs(By(fs)).^2)); r.it(q)=it; r.res(q)=df;
  wm=r.rpm(q)/60*2*pi; r.Pout(q)=T*wm; r.eff(q)=T*wm/max(T*wm+r.Pr(q)+r.Pcu(q)+r.Pfe(q),1e-9); r.Bt(q)=max(sqrt(mj(fs)));
end
if cal<8, if abs(r.I(1)/r.I0-1)<.01, ncal=1; else, if r.I(1)>r.I0, hi=beta; else, lo=beta; end; beta=(lo+hi)/2; end, end
end
r.beta=beta; r.balance=r.T.*slips*w0/p./max(r.Pr,1e-9);      % should be 1: slip power equals rotor loss
[r.Tpk,i]=max(r.T); r.slip_pk=slips(i); r.R=cu.R; r.M=M; r.B=[Bx By];
end

function I0=noload(m,M,cu,w0,Vp)
% rotate the current vector over 60 degrees and keep the fundamental flux
ph=(0:m.phases-1)'*2*pi/m.phases; lo=0; hi=[]; I=m.I*sqrt(2)*.5;
for it=1:14
  l=0; A=[]; for k=0:3, t=k*pi/12; [A,s]=mk_solve(m,M,0,I*cos(t-ph)/m.paths,A); l=l+2/m.phases*sum(s.lambda.*exp(1i*ph))/m.paths*exp(-1i*t)/4; end
  V=abs(cu.R*I+1i*w0*(cu.Lew*I+real(l))); if abs(V/Vp-1)<2e-3, break; end
  if V<Vp, lo=I; else, hi=I; end; if isempty(hi), I=I*max(1.15,min(2,Vp/V)); else, I=(lo+hi)/2; end
end
I0=I/sqrt(2);
end

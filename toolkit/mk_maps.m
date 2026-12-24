function mp=mk_maps(m,varargin)
% MK_MAPS  Flux, torque and loss tables over the Id/Iq plane.
%   mp = mk_maps(m)                     5 x 5 grid up to 1.5 x m.I
%   mp = mk_maps(m,'Imax',60,'n',7)     Imax in A rms
% These tables feed mk_perf (efficiency maps, field weakening) and give the
% D-Q model for a controller: mp.id, mp.iq, mp.lamd(id,iq), mp.lamq, mp.T
o=struct('Imax',1.5*m.I,'n',5,'steps',12,'verbose',false); for k=1:2:numel(varargin), o.(varargin{k})=varargin{k+1}; end
Ms=mk_slices(m); Ip=sqrt(2)*o.Imax; mp.id=linspace(-Ip,0,o.n); mp.iq=linspace(0,Ip,o.n); z=zeros(o.n);
mp.lamd=z; mp.lamq=z; mp.T=z; mp.Ph=z; mp.Pe=z; mp.Px=z;
for a=1:o.n, for b=1:o.n
  id=mp.id(a); iq=mp.iq(b); I=hypot(id,iq)/sqrt(2); g=atan2(-id,iq)*180/pi;
  r=mk_run(m,'I',I,'gamma',g,'steps',o.steps,'Ms',Ms);
  mp.lamd(a,b)=r.lamd; mp.lamq(a,b)=r.lamq; mp.T(a,b)=r.T_dq;
  mp.Ph(a,b)=r.Pfe_h/r.f; mp.Pe(a,b)=(r.Pfe_e+r.Pmag+r.Pfe_r)/r.f^2; mp.Px(a,b)=r.Pprox/r.f^2;
end, if o.verbose, fprintf('  map row %d of %d\n',a,o.n); end, end
cu=mk_copper(m,Ms); mp.R=cu.R; mp.Lew=cu.Lew; mp.p=m.poles/2; mp.phases=m.phases; mp.Imax=o.Imax; mp.Vdc=m.Vdc;
mp.lam0=mp.lamd(end,1); e=max(1,o.n-1);
mp.Ld=(mp.lamd(end,1)-mp.lamd(e,1))/(mp.id(end)-mp.id(e)); mp.Lq=mp.lamq(end,2)/mp.iq(2);
mp.char_ratio=abs(mp.lam0/mp.Ld)/sqrt(2)/m.I;   % characteristic current / rated current
end

function a=mk_analytic(m)
% MK_ANALYTIC  Instant hand-calculation sizing for surface-magnet and Halbach
% motors (radial or axial). Expect 5-15% error; use it to narrow the choices,
% then confirm with mk_run.
if ~any(strcmp(m.rotor,{'spm','halbach'})), error('mk_analytic covers spm and halbach rotors'); end
mm=1e-3; pm=mk_materials(m.magnet,m.T_mag); w=mk_winding(m); p=m.poles/2; ax=strcmp(m.type,'axial');
half=1+(ax && ~strcmp(m.topology,'SR'));
if ax, R=(m.Do+m.Di)/4*mm; L=(m.Do-m.Di)/2*mm; else, R=m.Dgap/2*mm; L=m.L*mm; end
hm=m.mag_h*mm; if half==2 && strcmp(m.topology,'SRS') && m.yokeless, hm=hm/2; end
g=m.gap*mm; ts=2*pi*R/m.slots;
if m.stator_core
  b=m.slot_open*mm; if m.tip_h==0, b=ts-m.tooth_w*mm; end
  gm=4/pi*(b/2/g*atan(b/2/g)-log(sqrt(1+(b/2/g)^2))); kc=ts/(ts-gm*g); ge=kc*g; h=0;
else, ge=g; h=m.slot_h*mm/half; end
% exact slotless field (Laplace) with the Carter-corrected gap
sd=1; if strcmp(m.type,'outer'), sd=-1; end
v=p; Rf=R; if ax, Rf=2000*(hm+ge+h); v=p*Rf/R; end     % flat machine = very large radius
if v==1, v=1.0001; end
rm=Rf-sd*g; rs=rm+sd*(ge+h); rb=rm-sd*hm; x=m.mag_arc*pi/2;
if ax && strcmp(m.rotor,'spm') && ~strcmp(m.mag_shape,'sector'), x=min(pi/2,m.mag_w*mm/2/R*p); end
iron=m.rotor_core || (half==2 && strcmp(m.topology,'SRS') && m.yokeless); rw=rs; if h>0, rw=rs-sd*h/2; end
if strcmp(m.rotor,'spm'), a.Bg1=abs(slotless(4/pi*pm.Br*sin(x),0,pm.mur,v,rm,rs,rb,sd,iron,rw));
else, c=pm.Br*sin(pi/2/m.halbach_seg)/(pi/2/m.halbach_seg);
  a.Bg1=max(abs(slotless(c,c,pm.mur,v,rm,rs,rb,sd,iron,rw)),abs(slotless(c,-c,pm.mur,v,rm,rs,rb,sd,iron,rw))); end
nc=w.coils_per_phase; N=nc*m.turns*half/m.paths; cu=mk_copper(m);
a.kw1=w.kw1; a.lambda=2*N*w.kw1*a.Bg1*R*L/p*m.k3d; a.Kt=m.phases/2*p*a.lambda*sqrt(2);
a.T=a.Kt*m.I*cos(m.gamma*pi/180); a.we=m.rpm/60*2*pi*p; a.emf1=a.we*a.lambda;
a.Lm=m.phases/2*4/pi*4e-7*pi/(ge+h+hm/pm.mur)*(N/half*w.kw1/p)^2*R*L*2*half/1;
a.R=cu.R; a.Pcu=m.phases*cu.R*m.I^2; a.J=cu.J; a.shear=a.T/(2*pi*R^2*L*half); a.rpm_noload=m.Vdc/sqrt(3)/(a.lambda*p)*60/2/pi;
a.Kv_line=60/(2*pi)/(sqrt(3)*a.lambda*p);
end

function B=slotless(Mr,Mt,mur,v,rm,rs,rb,sd,iron,rw)
% scalar potential: magnet a r^v + b r^-v + K r, gap c r^v + d r^-v (r scaled by rm)
K=(Mr+v*Mt)/(mur*(1-v^2)); x=rb/rm; y=rs/rm;
if iron, r1=[x^v x^-v 0 0]; y1=-K*x;
else, s=sd*v; r1=[mur*v*x^v-s*x^v, -mur*v*x^-v-s*x^-v, 0 0]; y1=Mr*x-mur*K*x+s*K*x; end
X=[r1; 1 1 -1 -1; -mur*v mur*v v -v; 0 0 y^v y^-v]; c=X\[y1;-K;-(Mr-mur*K);0]; z=rw/rm;
B=-v*(c(3)*z^(v-1)-c(4)*z^(-v-1));
end

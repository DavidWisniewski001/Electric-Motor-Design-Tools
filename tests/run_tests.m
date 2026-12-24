% RUN_TESTS  Checks the toolkit against known answers. Takes a few minutes.
here=fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here,'..','toolkit')); bad=0; warning('off','Octave:nearly-singular-matrix');
% 1 winding factors from the published tables
K=[12 10 .9330;9 8 .9452;12 14 .9330;36 4 .9598;48 8 .9659;12 8 .8660]; for k=1:size(K,1), w=mk_winding(K(k,1),K(k,2)); bad=bad+~chk(sprintf('winding factor %ds%dp',K(k,1:2)),w.kw1,K(k,3),1e-3); end
% 2 exact slotless field (Laplace) against the mesh
m=mk_motor('servo','slot_shape','slot','slot_w',.15,'slot_open',.15,'yoke_h',40,'rotor_yoke',18,'mag_arc',.8,'gap',1,'mesh',2);
M=mk_mesh(m); [A,s]=mk_solve(m,M,0,[0;0;0]); pm=mk_materials(m.magnet,m.T_mag); r0=.0295; gp=find(M.isgap); sel=abs(M.rc(gp)-r0)<.26e-3; wt=M.area(gp(sel));
for n=[1 3 7], v=n*5; Mn=2*pm.Br*.8*sin(n*pi*.4)/(n*pi*.4); K=Mn/(pm.mur*(1-v^2)); x=25.5/29; y=30/29; X=[x^v x^-v 0 0;1 1 -1 -1;-pm.mur*v pm.mur*v v -v;0 0 y^v y^-v]; c=X\[-K*x;-K;-(Mn-pm.mur*K);0]; z=29.5/29;
  bad=bad+~chk(sprintf('air-gap field harmonic %d vs exact (T)',n),2*sum(s.Br(sel).*sin(v*M.tc(gp(sel))).*wt)/sum(wt),-v*(c(3)*z^(v-1)-c(4)*z^(-v-1))*(-1)^((n-1)/2),.03); end
% 3 two independent torque calculations: air-gap stress and flux linkage
L={'servo','outrunner','ipm','spoke','halbach','synrm','pmasr','axial_sr','axial_yasa','axial_srs','axial_torus','axial_halbach','pcb'};
for k=1:numel(L), r=mk_run(mk_motor(L{k})); bad=bad+~chk(['torque two ways: ' strrep(L{k},'_',' ')],r.Tavg,r.T_dq,.03); end
% 4 magnet eddy loss: time stepping against the resistance-limited formula
m=mk_motor('servo'); a=mk_run(m); b=mk_run(m,'eddy',true); bad=bad+~chk('magnet loss, two methods (W)',b.Pmag,a.Pmag,.05);
% 5 finer mesh must not change the answer
b=mk_run(mk_motor('servo','mesh',2)); bad=bad+~chk('torque, normal vs double mesh',a.Tavg,b.Tavg,.01);
% 6 induction: slip power equals rotor loss, no-load current matches full solver
m=mk_motor('induction'); r=mk_induction(m,[.02 .05]); bad=bad+~chk('induction slip power / rotor loss',r.balance(2),1,.03);
r=mk_induction(m,1e-6); bad=bad+~chk('induction no-load current vs nonlinear solver (A)',r.I,r.I0,.03);
% 7 switched reluctance: torque from stored energy
m=mk_motor('srm'); r=mk_srm(m,'n',10,'pos',30); W=cumtrapz(r.i,r.lam,2); th=r.th'; T=(W(3:end,end)-W(1:end-2,end))./(th(3:end)-th(1:end-2)); bad=bad+~chk('reluctance torque: stress vs energy (Nm)',max(r.T(:)),max(T),.05);
% 8 optimizer on a problem with a known answer
q=mk_optimize(@(x) deal([x(1) (1+3*x(2))*(1-sqrt(x(1)/(1+3*x(2))))],[]),[0 0],[1 1],'init',12,'iter',6,'verbose',false); P=q.F(q.pareto,:);
bad=bad+~chk('optimizer: 1 + distance from true front',1+mean(P(:,2)-1+sqrt(P(:,1))),1,.02);
if bad==0, fprintf('\nAll checks passed.\n'); else, fprintf('\n%d checks FAILED.\n',bad); end

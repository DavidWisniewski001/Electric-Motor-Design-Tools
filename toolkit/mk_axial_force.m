function r=mk_axial_force(m,offs)
% MK_AXIAL_FORCE  Magnetic pull in axial motors, and what happens when the
% middle part sits off-centre. offs: offsets in mm. r.single = pull across one
% gap (N), r.net = leftover force on the centre part for each offset.
if ~strcmp(m.type,'axial'), error('mk_axial_force is for axial motors'); end
if nargin<2, offs=[0 .1 .2 .3]*m.gap; end
r.offset=offs; r.single=pull(m); r.net=zeros(size(offs));
if strcmp(m.topology,'SR'), r.net(:)=r.single; return; end
for k=1:numel(offs)
  if offs(k)==0, continue; end
  a=m; a.gap=m.gap-offs(k); b=m; b.gap=m.gap+offs(k); if a.gap<=0, error('offset closes the gap'); end
  r.net(k)=pull(a)-pull(b);
end
r.stiffness=max(r.net)/max(max(offs),eps)*1e3;
end
function F=pull(m)
F=0; mu0=4e-7*pi; Ms=mk_slices(m); for q=1:numel(Ms), M=Ms{q}; n=4; for k=1:n
  [~,s]=mk_solve(m,M,round((k-1)*M.Ns*M.t/lcm(m.slots,m.poles)/n),zeros(m.phases,1)); ar=M.area(M.isgap);
  F=F+sum((s.Br.^2-s.Bt.^2).*ar)/(2*mu0*M.gap)*M.L*M.t/n; end, end
end

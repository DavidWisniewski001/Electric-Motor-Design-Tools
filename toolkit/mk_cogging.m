function c=mk_cogging(m)
% MK_COGGING  Cogging torque over one cogging period, every mesh step.
Ms=mk_slices(m); M=Ms{1}; per=M.Ns*M.t/lcm(m.slots,m.poles); T=zeros(1,per);
for q=1:numel(Ms), A=[]; for k=1:per
  [A,s]=mk_solve(m,Ms{q},k-1+Ms{q}.skewcol,zeros(m.phases,1),A); T(k)=T(k)+s.T; end, end
c.deg=(0:per)*M.colw*180/pi; c.T=[T T(1)]; c.pp=max(T)-min(T); c.period=c.deg(end);
end

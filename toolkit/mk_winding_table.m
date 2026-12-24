function T = mk_winding_table(slots, poles, phases)
% MK_WINDING_TABLE  Compare every slot/pole combination.
%   mk_winding_table(6:3:24, 4:2:20)
% Prints the winding factor for each balanced combination ('--' = unusable)
% and returns rows [slots poles span kw1 LCM GCD]. High kw1 = more torque per
% amp, high LCM = less cogging, GCD of 1 = sideways pull on the shaft.
if nargin<1, slots=6:3:24; end
if nargin<2, poles=4:2:20; end
if nargin<3, phases=3; end
T=[]; fprintf('kw1    '); fprintf('%7dp', poles); fprintf('\n');
for Q=slots
  fprintf('%4ds  ',Q);
  for P=poles
    ok=false;
    if Q~=P && mod(Q,phases)==0
      w=mk_winding(Q,P,[],2,phases); ok=w.ok && w.kw1>0.4;
    end
    if ok, fprintf('%8.3f',w.kw1); T(end+1,:)=[Q P w.span w.kw1 w.lcm w.gcd]; %#ok<AGROW>
    else, fprintf('      --'); end
  end
  fprintf('\n');
end
end

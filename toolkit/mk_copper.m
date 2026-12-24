function c=mk_copper(m,Ms)
% MK_COPPER  Conductor size, turn length, phase resistance and end inductance.
if nargin<2, Ms=mk_slices(m); end
mm=1e-3; Q=m.slots; w=Ms{1}.w; As=inf; for k=1:numel(Ms), As=min(As,mean(Ms{k}.Aside(:))); end
c.Aside=As; per=m.turns; if m.layers==1, per=per/2; end    % turns sharing one slot side
switch m.wire
  case 'pcb', Ac=m.wire_w*m.wire_h*mm^2*m.strands; c.d=m.wire_w*mm;
  case 'rect'
    if isempty(m.wire_w), Ac=m.fill*As/per; c.d=sqrt(Ac/m.strands); else, Ac=m.wire_w*m.wire_h*mm^2*m.strands; c.d=m.wire_h*mm; end
  otherwise
    if isempty(m.wire_d), Ac=m.fill*As/per; c.d=sqrt(4*Ac/m.strands/pi); else, Ac=m.strands*pi/4*(m.wire_d*mm)^2; c.d=m.wire_d*mm; end
end
c.Ac=Ac; c.fill=Ac*per/As; c.awg=36-39*log(c.d/0.127e-3)/log(92);
if strcmp(m.type,'axial')
  La=(m.Do-m.Di)/2*mm; e=@(r) 1.25*w.span*2*pi*r/Q;
  Le=(e(m.Do/2*mm)+e(m.Di/2*mm)); half=1+~strcmp(m.topology,'SR');
else
  La=m.L*mm; sg=1-2*strcmp(m.type,'outer'); r=(m.Dgap/2+sg*m.slot_h/2)*mm;
  Le=2*1.3*w.span*2*pi*r/Q; if w.span>1, Le=Le+4*.008; end; half=1;
end
c.La=La; c.Lend=Le/2; c.Lturn=2*La+Le; nc=w.coils_per_phase;
rho=1/getfield(mk_materials('copper',m.T_cu),'sigma'); %#ok<GFLD>
c.sigma=1/rho; c.R=rho*c.Lturn*m.turns*nc*half/(Ac*m.paths^2);
c.mass=8960*c.Lturn*m.turns*nc*m.phases*half*Ac; c.vol_active=2*La*m.turns*nc*m.phases*half*Ac;
% end winding inductance, half-circle loop estimate
rg=sqrt(Ac*m.turns/pi)*.78; x=max(c.Lend/pi,1.5*rg);
c.Lew=nc*half*m.turns^2/m.paths^2*4e-7*pi*x*max(0,log(8*x/rg)-2)*.5;
c.J=m.I/m.paths/Ac*1e-6; c.series=nc*half/m.paths*m.turns;
if c.fill>.75 && ~strcmp(m.wire,'rect'), warning('mk_copper: slot fill is %.0f%%, the wire will not fit',100*c.fill); end
end

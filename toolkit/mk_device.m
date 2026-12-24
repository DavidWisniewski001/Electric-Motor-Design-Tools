function v=mk_device(name)
% MK_DEVICE  Transistor + diode data for inverter losses. Example values; copy
% the struct and type in numbers from your own part's datasheet.
%  V0,Ron switch on-state; Vd,Rd diode; Eon/Eoff/Err (J) at Vref, Iref
switch name
  case 'sic',    v=struct('V0',0,  'Ron',21e-3, 'Vd',1.2,'Rd',12e-3,'Eon',.45e-3,'Eoff',.16e-3,'Err',.05e-3,'Vref',800,'Iref',50);
  case 'igbt',   v=struct('V0',.9, 'Ron',16e-3, 'Vd',.9, 'Rd',12e-3,'Eon',2.2e-3,'Eoff',1.9e-3,'Err',1.4e-3,'Vref',600,'Iref',50);
  case 'mosfet', v=struct('V0',0,  'Ron',3e-3,  'Vd',.7, 'Rd',4e-3, 'Eon',60e-6, 'Eoff',50e-6, 'Err',20e-6, 'Vref',48, 'Iref',50);
  otherwise, error('mk_device: use sic, igbt or mosfet');
end
v.name=name;
end

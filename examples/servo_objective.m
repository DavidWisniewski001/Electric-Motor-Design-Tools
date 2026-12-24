function [f,g] = servo_objective(x)
% Objectives: mass and loss at 5 Nm. Constraints: slot current density, demagnetisation.
m = mk_motor('servo','tooth_w',x(1),'mag_h',x(2),'mag_arc',x(3),'yoke_h',x(4),'slot_h',x(5));
r = mk_run(m,'steps',10);
r = mk_run(m,'steps',10,'I',m.I*5/r.Tavg);            % rescale current to reach 5 Nm
f = [r.mass, r.Ploss];
g = [r.J-9, r.demag.frac-0.001, 4.9-r.Tavg];         % all must be <= 0
end

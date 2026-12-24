% Pancake motors side by side, plus the pull on an off-centre stator.
addpath(fullfile(fileparts(mfilename('fullpath')),'..','toolkit'));
L = {'axial_sr','axial_yasa','axial_srs','axial_torus','axial_halbach','pcb'};
for k = 1:numel(L)
  m = mk_motor(L{k}); r = mk_run(m);
  fprintf('%-14s %6.2f Nm  %5.1f%% efficient  %5.2f kg  %5.2f Nm/kg\n', L{k}, r.Tavg, 100*r.eff, r.mass, r.Tavg/r.mass);
end
m = mk_motor('axial_yasa'); f = mk_axial_force(m, [0 .1 .2 .3]);
fprintf('Pull across one gap %.0f N, leftover force %.0f N at 0.3 mm off-centre\n', f.single, f.net(end));

% A small 12-slot 14-pole outrunner: quick sizing, field solution, cogging, export.
addpath(fullfile(fileparts(mfilename('fullpath')),'..','toolkit'));
m = mk_motor('outrunner','magnet','N45SH','turns',12);
a = mk_analytic(m); fprintf('Quick sizing: %.2f Nm, Kv = %.0f rpm/V\n', a.T, a.Kv_line);
r = mk_run(m); mk_report(m, r);
c = mk_cogging(m); fprintf('Cogging torque %.4f Nm peak-to-peak\n', c.pp);
figure; mk_plot_field(m, r); figure; mk_plot_run(m, r);
figure; plot(c.deg, c.T); xlabel('Rotor angle (deg)'); ylabel('Cogging torque (Nm)');
mk_export(m, 'outrunner', r);   % DXF, STL, CSV, MAT in the current folder

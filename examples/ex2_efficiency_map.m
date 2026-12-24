% Efficiency map, field weakening and Id/Iq tables for a traction motor.
addpath(fullfile(fileparts(mfilename('fullpath')),'..','toolkit'));
m = mk_motor('ipm');
mp = mk_maps(m, 'Imax', 200, 'n', 6, 'verbose', true);     % a couple of minutes
q = mk_perf(mp, 'rpm', linspace(0,12000,61), 'Vdc', 400);
fprintf('Ld %.3f mH, Lq %.3f mH, magnet flux %.4f Wb\n', mp.Ld*1e3, mp.Lq*1e3, mp.lam0);
figure; mk_plot_perf(q); mk_export(mp, 'ipm');             % tables for a controller

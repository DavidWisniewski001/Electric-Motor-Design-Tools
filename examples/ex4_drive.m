% Motor, inverter and controller together.
addpath(fullfile(fileparts(mfilename('fullpath')),'..','toolkit'));
m = mk_motor('servo'); mp = mk_maps(m, 'n', 4);
modes = {'foc','hyst','sixstep'};
figure; for k = 1:3
  d = mk_drive(mp, 'mode', modes{k}, 'T', 4, 'rpm', 3000, 'dev', mk_device('sic'));
  fprintf('%-8s torque %.2f Nm, ripple %.2f, current distortion %.1f%%, inverter loss %.1f W\n', modes{k}, d.Tavg, d.ripple, 100*d.THD, d.Pinv);
  subplot(3,1,k); plot(d.t*1e3, d.i'); ylabel('A'); title(modes{k}); xlabel('ms'); end

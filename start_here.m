% START_HERE  Pick a motor, get a full result. Run this file in Octave or MATLAB.
root = fileparts(mfilename('fullpath')); addpath(fullfile(root,'toolkit'));
names = {'servo','outrunner','ipm','spoke','halbach','synrm','pmasr','srm','induction', ...
         'axial_sr','axial_yasa','axial_srs','axial_torus','axial_halbach','pcb'};
about = {'Inner-rotor servo motor','Drone / hub outrunner','Buried-magnet traction motor','Spoke rotor, cheap ferrite magnets', ...
  'Halbach-array rotor','Synchronous reluctance (no magnets)','Reluctance with ferrite assist','Switched reluctance (no magnets)', ...
  'Induction motor, squirrel cage','Pancake: one stator, one rotor','Pancake: yokeless stator, two rotors','Pancake: two stators, one rotor', ...
  'Pancake: stator with yoke, two rotors','Pancake: yokeless with Halbach rotors','Pancake: printed circuit board stator'};
fprintf('\nWhich motor?\n'); for k=1:numel(names), fprintf(' %2d  %s\n',k,about{k}); end
k = input('Number: '); m = mk_motor(names{k});
figure(1); clf; mk_plot_field(m,[]); drawnow; fprintf('Solving...\n');
switch m.rotor
  case 'cage'
    r = mk_induction(m); figure(2); clf; [ax,h1,h2]=plotyy(r.rpm,r.T,r.rpm,r.I); xlabel('Speed (rpm)'); ylabel(ax(1),'Torque (Nm)'); ylabel(ax(2),'Current (A rms)'); title('Torque and current');
    [e,i]=max(r.eff); fprintf('Best efficiency %.1f%% at %.0f rpm, %.1f Nm. Peak torque %.0f Nm.\n',100*e,r.rpm(i),r.T(i),r.Tpk);
  case 'srm'
    r = mk_srm(m); figure(2); clf; subplot(1,2,1); plot(r.i,r.lam(1:round(end/2),:)'); xlabel('Current (A)'); ylabel('Flux linkage (Wb)'); title('Magnetisation curves');
    subplot(1,2,2); plot(r.t,r.Ttot,r.t,r.Tph); xlabel('Rotor angle (deg)'); ylabel('Torque (Nm)'); legend('Total','One phase'); title(sprintf('Average %.1f Nm',r.Tavg));
  otherwise
    r = mk_run(m); mk_report(m,r); figure(1); clf; mk_plot_field(m,r); figure(2); clf; mk_plot_run(m,r);
end
fprintf('\nChange anything and rerun, e.g.  m.gap = 0.6; r = mk_run(m); mk_report(m,r)\n');

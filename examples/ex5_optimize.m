% Let the computer design it: lightest motor vs. lowest loss at a fixed torque.
addpath(fullfile(fileparts(mfilename('fullpath')),'..','toolkit'));
lb = [ 5   2.0  0.70  2.5  10 ];   % tooth width, magnet height, magnet arc, yoke, slot height
ub = [11   6.0  0.98  7.0  20 ];
fun = @(x) servo_objective(x);
r = mk_optimize(fun, lb, ub, 'init', 24, 'iter', 8, 'batch', 4);
P = r.pareto; figure; plot(r.F(r.feasible,1), r.F(r.feasible,2), '.', 'color', [.6 .6 .6]); hold on;
plot(r.F(P,1), r.F(P,2), 'ro-', 'linewidth', 1.5); xlabel('Active mass (kg)'); ylabel('Loss (W)'); legend('Tried','Best trade-offs');
disp('  mass_kg   loss_W   tooth_w  mag_h  mag_arc  yoke_h  slot_h'); disp([r.F(P,:) r.X(P,:)]);

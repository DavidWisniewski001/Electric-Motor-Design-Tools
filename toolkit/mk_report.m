function mk_report(m,r)
% MK_REPORT  Print an operating point in plain language.
c=r.cu; fprintf('\n==== %s: %s rotor, %s, %d slots / %d poles ====\n',m.name,m.rotor,m.type,m.slots,m.poles);
fprintf('Torque       %8.3f Nm   ripple %.3f Nm peak-to-peak (%.1f%%)\n',r.Tavg,r.ripple,100*r.ripple/max(abs(r.Tavg),1e-9));
fprintf('Speed        %8.0f rpm  shaft power %.1f W\n',r.rpm,r.Pout); fprintf('Efficiency   %8.1f %%    (magnetics only, no bearing or air drag)\n',100*r.eff);
fprintf('Current      %8.2f A rms   %.1f A/mm2 in the wire\n',r.Irms,r.J); fprintf('Phase volts  %8.1f V peak  back-EMF part %.1f V, needs a %.0f V DC bus\n',r.Vph1,r.emf1,r.Vph1*sqrt(3));
fprintf('Losses (W)   copper %.1f + AC %.1f | iron %.1f | magnets %.1f\n',r.Pcu,r.Pprox,r.Pfe,r.Pmag);
fprintf('Flux levels  gap %.2f T, teeth %.2f T, yoke %.2f T, rotor %.2f T\n',r.Bmax.gap1,r.Bmax.tooth,r.Bmax.yoke,r.Bmax.rotor);
fprintf('Winding      %.4f ohm/phase, bare wire %.2f mm (AWG %.0f), slot fill %.0f%%\n',c.R,c.d*1e3,c.awg,100*c.fill);
fprintf('Active mass  %8.2f kg   (iron %.2f, magnets %.2f, copper %.2f)\n',r.mass,r.m_fe+r.m_rfe,r.m_mag,c.mass);
if isfield(r.demag,'margin')
  if r.demag.frac>0, fprintf('MAGNET WARNING: %.1f%% of the magnet volume is at risk of permanent weakening\n',100*r.demag.frac);
  else, fprintf('Magnets      safe, %.0f%% margin at %.0f C\n',100*r.demag.margin,m.T_mag); end, end
if r.J>15, fprintf('Note: over 15 A/mm2 needs liquid or strong forced cooling.\n'); end
w=mk_winding(m); if w.pull, fprintf('Note: this slot/pole pair pulls sideways on the shaft (noise, bearing load).\n'); end
end

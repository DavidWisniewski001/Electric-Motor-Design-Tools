# Electric Motor Design Tools

Design and simulate electric motors in GNU Octave or MATLAB. Everything is plain `.m` files, with no toolboxes and no outside mesher or solver.

![Motor types](docs/images/motor_types.png)

## Start

1. Install [GNU Octave](https://octave.org) (free) or use MATLAB.
2. Open this folder and run `start_here`.
3. Pick a motor. You get the cross-section, field plot, torque, voltage, losses and efficiency.

Or type it yourself from this folder:

```matlab
addpath(fullfile(pwd,'toolkit'))
m = mk_motor('outrunner', 'gap', 0.4, 'turns', 14);   % start from a preset, change anything
r = mk_run(m);                                        % solve one electrical cycle
mk_report(m, r)                                       % plain-language summary
mk_plot_field(m, r)                                   % flux picture
```

Dimensions are in millimetres and currents in amps RMS. Every setting is explained at the top of `toolkit/mk_motor.m`.

## Motors

| Group | Presets |
|---|---|
| Radial, magnets | `servo` `outrunner` `ipm` `spoke` `halbach` |
| Radial, reluctance | `synrm` `pmasr` (ferrite assisted) `srm` (switched) |
| Induction | `induction` |
| Axial (pancake) | `axial_sr` `axial_yasa` `axial_srs` `axial_torus` `axial_halbach` `pcb` |

## Tools

| File | What it does |
|---|---|
| `mk_winding`, `mk_winding_table`, `mk_plot_winding` | Automatic winding layouts and winding factors; compare slot/pole combinations |
| `mk_materials` | Steels, magnets and conductors, adjusted for temperature |
| `mk_analytic` | Instant sizing for surface-magnet and Halbach motors |
| `mk_run` | Torque, voltage, copper, iron and magnet losses, demagnetization check. Add `'eddy',true` to solve magnet eddy currents in time |
| `mk_cogging` | Cogging torque, with or without skew |
| `mk_maps`, `mk_perf`, `mk_plot_perf` | Id/Iq tables, field weakening, efficiency maps |
| `mk_drive`, `mk_device` | Motor + controller + inverter: FOC with space-vector PWM, hysteresis, six-step; IGBT and MOSFET losses |
| `mk_induction` | Slip curves with skin effect in the rotor bars |
| `mk_srm` | Switched reluctance curves and chopped-current torque |
| `mk_axial_force` | Magnetic pull and off-centre force in axial motors |
| `mk_optimize` | Multi-goal optimizer: Latin hypercube, surrogate model, NSGA-II |
| `mk_export` | DXF outline, STL solids, CSV waveforms, MAT files |
| `mk_plot_field`, `mk_plot_run`, `mk_animate` | Pictures and animated GIF |

`examples/` has five worked examples. `help mk_run` (or any file name) shows its options.

![Field](docs/images/ipm_field.png)
![Efficiency map](docs/images/ipm_efficiency_map.png)

## How it works

Each motor is cut to its smallest repeating sector and meshed with a grid that bends to follow the slots and magnets. The nonlinear magnetic field is solved by Newton iteration. The rotor turns by whole grid steps, so nothing is re-meshed. Axial motors are cut into cylindrical slices, unrolled flat, solved and added up.

## Checks

Run `tests/run_tests.m` (about 3 minutes). Results on Octave 8.4:

| Check | Difference |
|---|---|
| Winding factors vs published tables | below 0.01% |
| Main air-gap field vs exact slotless solution | 0.04% |
| Torque by two independent methods, 13 motors | 0.1 to 1.7% |
| Magnet eddy loss, time stepping vs formula | 1.2% |
| Torque, normal vs double-density mesh | 0.13% |
| Induction slip power vs rotor loss | 0.6% |
| Switched reluctance torque, stress vs stored energy | 2.9% |

These show the maths is consistent. They are **not** a comparison with a built motor or with commercial 3D software.

## Limits

- **Not tested in MATLAB.** It is written to run there, but only Octave has been used so far.
- **Ends are ignored.** The field is 2D per slice. Short radial motors and axial motors lose some flux at the ends, so real torque will be lower. Set `m.k3d` (for example 0.92) to allow for it.
- **Materials are typical values.** Replace them with supplier datasheet numbers.
- **AC copper loss** covers the slot field only, not circulating currents between strands. PCB traces assume the field crosses the trace width.
- **PWM and motor field are not solved together.** `mk_drive` uses fixed inductances, and PWM does not add to iron or magnet loss.
- **Induction** uses one frequency, with saturation matched at no load. Space-harmonic losses are approximate.
- **No heat, stress or vibration.** Reported efficiency leaves out bearings and air drag.
- **No STEP import or export**, and no Simscape models.
- **Unusual shapes** (V-shaped magnets, hairpin slots) need a new entry in `mk_mesh.m`.

Build and test a prototype before relying on these numbers. Check wiring, magnet retention and shaft speed separately.

function m = mk_motor(preset, varargin)
% MK_MOTOR  Create a motor description from a preset, then change any field.
%   m = mk_motor('servo')
%   m = mk_motor('outrunner','slots',9,'poles',12,'gap',0.4)
%   mk_motor('list') prints the presets.
%
% All dimensions are in MILLIMETRES, currents in A (RMS per phase), angles in
% degrees, temperatures in C.
%
% Types    : 'inner' (rotor inside), 'outer' (outrunner), 'axial' (pancake)
% Rotors   : 'spm' surface magnet, 'halbach', 'ipm' buried arc magnet, 'spoke',
%            'synrm' reluctance, 'pmasr' magnet-assisted reluctance,
%            'srm' switched reluctance, 'cage' induction
% Topology : (axial only) 'SR' one stator + one rotor, 'RSR' two rotors around
%            a stator, 'SRS' two stators around a rotor.
%            m.yokeless = true lets flux pass straight through the middle part.
%            For RSR/SRS 'turns' is turns per coil in EACH half of the machine.
names = {'servo','outrunner','ipm','spoke','halbach','synrm','pmasr','srm', ...
         'induction','axial_sr','axial_yasa','axial_srs','axial_torus','axial_halbach','pcb'};
if nargin < 1 || strcmp(preset,'list')
  fprintf('Motor presets:\n'); fprintf('  %s\n', names{:});
  m = names; return;
end
% ---- common defaults ----
m.name = preset; m.type = 'inner'; m.rotor = 'spm'; m.topology = 'SR'; m.yokeless = false;
m.phases = 3; m.slots = 12; m.poles = 10;
m.Dgap = 60;        % stator surface diameter at the air gap (radial motors)
m.L = 50;           % stack length (radial motors)
m.Do = 120; m.Di = 70;  % active outer/inner diameter (axial motors)
m.nslice = 1;       % cylindrical slices (axial) or skew slices (radial)
m.skew = 0;         % total rotor skew, mechanical degrees
m.gap = 0.8;
m.slot_shape = 'tooth';  % 'tooth' parallel tooth, 'slot' parallel slot, 'wedge' constant angle
m.tooth_w = 8; m.slot_w = 8; m.slot_frac = 0.5;
m.slot_open = 2.5; m.tip_h = 1.2; m.slot_h = 14; m.yoke_h = 5;
m.stator_core = true;    % false = coreless / PCB stator
m.mag_h = 3.5; m.mag_arc = 0.85; m.mag_shape = 'sector'; m.mag_w = 20; % 'sector','rect','round'
m.mag_dir = 'radial';    % 'radial' or 'parallel'
m.halbach_seg = 4;       % magnet pieces per pole
m.mag_seg = 1; m.mag_axial_seg = 1;  % segmentation used for magnet eddy loss
m.rotor_yoke = 5; m.rotor_core = true;
m.bridge = 1.0; m.barrier = 0.08;    % buried rotors
m.barriers = 3; m.insul = 0.4;       % reluctance rotors
m.bars = 28; m.bar_w = 5; m.bar_h = 14; m.bar_open = 1; m.bar_tip = 1; m.ring_area = 200;
% turns per coil. layers = 1 has half as many coils, so double the turns to match.
m.turns = 20; m.paths = 1; m.span = []; m.layers = 2;
m.fill = 0.42; m.wire_d = []; m.strands = 1; m.wire = 'round'; % 'round','rect','pcb'
m.wire_w = []; m.wire_h = [];        % rect wire or PCB trace width / copper thickness
m.steel = 'M270-35A'; m.rotor_steel = ''; m.magnet = 'N42SH';
m.bar_mat = 'aluminium'; m.stack = 0.96;
m.T_mag = 80; m.T_cu = 100; m.k3d = 1.0;  % k3d: end-effect factor on flux and torque
m.I = 10; m.gamma = 0; m.rpm = 3000; m.Vdc = 320; m.freq = 50; m.Vph = 230;
m.mesh = 1;         % mesh density multiplier
% ---- presets ----
switch preset
  case 'servo'
  case 'outrunner'
    m.type='outer'; m.slots=12; m.poles=14; m.Dgap=42; m.L=15; m.gap=0.3;
    m.tooth_w=4.2; m.slot_open=1.6; m.tip_h=0.9; m.slot_h=9; m.yoke_h=3;
    m.mag_h=2; m.mag_arc=0.9; m.rotor_yoke=1.8; m.turns=12; m.I=12; m.rpm=5000; m.Vdc=48;
    m.steel='M235-20'; m.magnet='N45SH';
  case 'ipm'
    m.rotor='ipm'; m.slots=48; m.poles=8; m.Dgap=130; m.L=80; m.gap=0.8; m.tooth_w=4.8;
    m.slot_open=2; m.tip_h=1.2; m.slot_h=22; m.yoke_h=14; m.mag_h=5; m.mag_arc=0.78;
    m.bridge=2.0; m.rotor_yoke=18; m.turns=5; m.paths=2; m.I=140; m.gamma=30; m.rpm=4000; m.Vdc=400;
  case 'spoke'
    m.rotor='spoke'; m.poles=10; m.slots=12; m.mag_h=14; m.mag_arc=0.22; m.rotor_yoke=5; m.magnet='Ferrite-Y30BH';
  case 'halbach'
    m.rotor='halbach'; m.mag_h=5; m.rotor_yoke=4; m.rotor_core=false;
  case {'synrm','pmasr'}
    m.rotor=preset; m.slots=36; m.poles=4; m.Dgap=100; m.L=100; m.gap=0.5; m.tooth_w=4.6;
    m.slot_open=2.4; m.tip_h=1; m.slot_h=18; m.yoke_h=15; m.rotor_yoke=0; m.mag_h=35; m.bridge=0.8;
    m.turns=12; m.I=14; m.gamma=50; m.rpm=1500; m.Vdc=560; m.magnet='Ferrite-Y30BH';
  case 'srm'
    m.rotor='srm'; m.slots=12; m.poles=8; m.Dgap=90; m.L=90; m.gap=0.4; m.tooth_w=11.5;
    m.tip_h=0; m.slot_h=22; m.slot_open=11.5; m.yoke_h=11; m.mag_h=11; m.mag_arc=0.36; m.rotor_yoke=12;
    m.turns=40; m.I=20; m.rpm=3000;
  case 'induction'
    m.rotor='cage'; m.slots=36; m.poles=4; m.Dgap=110; m.L=120; m.gap=0.5; m.tooth_w=5;
    m.slot_open=2.6; m.tip_h=1; m.slot_h=17; m.yoke_h=17; m.rotor_yoke=18; m.turns=14; m.steel='M400-50A';
    m.I=9; m.rpm=1440;
  case 'axial_sr'
    m.type='axial'; m.gap=1; m.nslice=3; m.tooth_w=11; m.slot_open=3; m.tip_h=2; m.slot_h=16;
    m.yoke_h=8; m.mag_h=4; m.mag_arc=0.8; m.rotor_yoke=7; m.turns=20;
  case 'axial_yasa'
    m.type='axial'; m.topology='RSR'; m.yokeless=true; m.gap=1; m.nslice=3; m.slot_shape='slot';
    m.slot_w=12; m.slot_open=4; m.tip_h=2; m.slot_h=24; m.mag_h=5; m.mag_arc=0.8; m.rotor_yoke=7;
    m.Do=160; m.Di=95; m.turns=12; m.I=25; m.steel='SMC';
  case 'axial_srs'
    m.type='axial'; m.topology='SRS'; m.yokeless=true; m.gap=1; m.nslice=3; m.tooth_w=11; m.slot_open=3;
    m.tip_h=2; m.slot_h=14; m.yoke_h=8; m.mag_h=8; m.mag_arc=0.8; m.turns=16;
  case 'axial_torus'
    m.type='axial'; m.topology='RSR'; m.gap=1; m.nslice=3; m.tooth_w=11; m.slot_open=3;
    m.tip_h=2; m.slot_h=14; m.yoke_h=16; m.mag_h=4; m.mag_arc=0.8; m.rotor_yoke=7; m.turns=16;
  case 'axial_halbach'
    m.type='axial'; m.topology='RSR'; m.yokeless=true; m.rotor='halbach'; m.rotor_core=false; m.gap=1;
    m.nslice=3; m.slot_shape='slot'; m.slot_w=12; m.slot_open=4; m.tip_h=2; m.slot_h=24; m.mag_h=8;
    m.rotor_yoke=5; m.Do=160; m.Di=95; m.turns=12; m.I=25; m.steel='SMC';
  case 'pcb'
    m.type='axial'; m.topology='RSR'; m.yokeless=true; m.stator_core=false; m.gap=0.8; m.nslice=3;
    m.slot_shape='wedge'; m.slot_frac=0.8; m.slot_open=0; m.tip_h=0; m.slot_h=2.4; m.mag_h=5; m.mag_arc=0.8;
    m.rotor_yoke=5; m.Do=100; m.Di=55; m.slots=12; m.poles=16; m.turns=16; m.wire='pcb';
    m.wire_w=1.0; m.wire_h=0.07; m.strands=2; m.I=2.5; m.rpm=3000; m.Vdc=48;
  otherwise
    error('mk_motor: unknown preset "%s". Use mk_motor(''list'').', preset);
end
for k = 1:2:numel(varargin)
  if ~isfield(m, varargin{k}), error('mk_motor: no field called "%s"', varargin{k}); end
  m.(varargin{k}) = varargin{k+1};
end
if isempty(m.rotor_steel), m.rotor_steel = m.steel; end
mk_check(m);
end

function mk_check(m)
if mod(m.poles,2), error('poles must be even'); end
if m.gap <= 0, error('gap must be positive'); end
if m.mag_arc <= 0 || m.mag_arc > 1, error('mag_arc must be between 0 and 1'); end
if strcmp(m.type,'axial')
  if m.Do <= m.Di, error('Do must be larger than Di'); end
  if any(strcmp(m.rotor,{'synrm','pmasr','cage'})), error('%s rotors are radial only', m.rotor); end
end
if strcmp(m.type,'outer') && any(strcmp(m.rotor,{'synrm','pmasr'}))
  error('%s rotors are available for inner-rotor motors only', m.rotor);
end
end

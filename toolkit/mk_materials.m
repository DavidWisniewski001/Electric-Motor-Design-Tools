function d = mk_materials(name, T)
% MK_MATERIALS  Material data.  d = mk_materials(name, temperature_C)
%   mk_materials('list') prints what is available.
% The values are TYPICAL figures for each grade, good for early design.
% Replace them with your supplier's datasheet before you build anything.
%   Steel : B-H curve, density, loss = kh*f*B^2 + kc*f^2*B^2  (W/kg)
%   Magnet: Br, mu_r, Hcj at temperature, resistivity, density
if nargin < 2, T = 20; end
steels  = {'M235-20','M270-35A','M400-50A','1010','SMC','CoFe'};
magnets = {'N35','N42','N45','N42SH','N45SH','N38UH','SmCo26','Ferrite-Y30BH','Bonded-NdFeB'};
cond    = {'copper','aluminium'};
if strcmp(name,'list')
  fprintf('Steels    : %s\n', strjoin(steels,', '));
  fprintf('Magnets   : %s\n', strjoin(magnets,', '));
  fprintf('Conductors: %s\n', strjoin(cond,', ')); d = [steels magnets cond]; return;
end
d.name = name;
Blam = [0 .2 .4 .6 .8 1 1.1 1.2 1.3 1.4 1.5 1.6 1.7 1.8 1.9 2.0 2.1];
switch name
  case 'M235-20',  H=[0 32 42 50 60 78 95 125 190 370 950 2300 4700 8500 14500 25000 60000]; s=[.0125 1.75e-5 7650];
  case 'M270-35A', H=[0 38 50 60 74 96 114 146 215 400 960 2250 4500 8000 14000 24000 58000]; s=[.0190 5.1e-5 7650];
  case 'M400-50A', H=[0 55 68 80 95 120 140 172 235 380 820 1900 3900 7200 12500 21500 52000]; s=[.0260 9.5e-5 7700];
  case '1010',     H=[0 90 135 175 230 320 400 520 730 1150 2000 3600 6200 10000 16000 27000 65000]; s=[.0600 2.0e-3 7850];
  case 'SMC',      H=[0 330 560 820 1200 1850 2400 3200 4500 6600 10000 15500 24000 36000 53000 78000 120000]; s=[.0900 3.0e-5 7450];
  case 'CoFe'
    Blam=[0 .2 .4 .6 .8 1 1.2 1.4 1.6 1.8 1.9 2.0 2.1 2.2 2.25 2.3 2.35];
    H=[0 18 26 34 42 52 66 90 130 230 360 700 1700 5000 9500 22000 52000]; s=[.0210 5.0e-5 8120];
  otherwise, H = [];
end
if ~isempty(H)
  d.kind='steel'; d.B=Blam; d.H=H; d.kh=s(1); d.kc=s(2); d.rho=s(3); return;
end
%            Br20   mur   Hcj20   aBr     bHcj    res      dens  minT maxT
switch name
  case 'N35',           v=[1.19 1.05  955e3 -.0012 -.0062 1.5e-6 7500  80];
  case 'N42',           v=[1.30 1.05  955e3 -.0012 -.0062 1.5e-6 7500  80];
  case 'N45',           v=[1.35 1.05  955e3 -.0012 -.0062 1.5e-6 7500  80];
  case 'N42SH',         v=[1.30 1.05 1592e3 -.0012 -.0055 1.5e-6 7550 150];
  case 'N45SH',         v=[1.35 1.05 1592e3 -.0012 -.0055 1.5e-6 7550 150];
  case 'N38UH',         v=[1.24 1.05 1990e3 -.0011 -.0051 1.5e-6 7600 180];
  case 'SmCo26',        v=[1.04 1.08 1400e3 -.0004 -.0025 8.5e-7 8300 300];
  case 'Ferrite-Y30BH', v=[0.39 1.06  240e3 -.0020  .0030 1.0e2  4900 250];
  case 'Bonded-NdFeB',  v=[0.68 1.20  720e3 -.0011 -.0040 1.8e-5 6000 120];
  otherwise, v = [];
end
if ~isempty(v)
  d.kind='magnet'; d.Br=v(1)*(1+v(4)*(T-20)); d.mur=v(2); d.Hcj=v(3)*(1+v(5)*(T-20));
  d.sigma=1/v(6); d.rho=v(7); d.Tmax=v(8); return;
end
switch name
  case 'copper',    d.kind='conductor'; d.sigma=5.8e7/(1+.00393*(T-20)); d.rho=8960;
  case 'aluminium', d.kind='conductor'; d.sigma=3.4e7/(1+.00403*(T-20)); d.rho=2700;
  otherwise, error('mk_materials: unknown material "%s"', name);
end
end

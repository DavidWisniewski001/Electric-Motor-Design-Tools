function w = mk_winding(m, poles, varargin)
% MK_WINDING  Automatic winding layout and winding factors.
%   w = mk_winding(m)                      for a motor struct
%   w = mk_winding(slots, poles)           stand-alone, 3 phases
%   w = mk_winding(slots, poles, span, layers, phases)
% w.W(phase,slot,side) = signed coil sides (multiply by turns for conductors)
% w.kw1 fundamental winding factor, w.h/w.kw harmonics (electrical order)
if isstruct(m)
  Q=m.slots; P=m.poles; y=m.span; lay=m.layers; nph=m.phases; srm=strcmp(m.rotor,'srm');
else
  Q=m; P=poles; y=[]; lay=2; nph=3; srm=false;
  if numel(varargin)>=1, y=varargin{1}; end
  if numel(varargin)>=2, lay=varargin{2}; end
  if numel(varargin)>=3, nph=varargin{3}; end
end
p = P/2; w.ok = true; w.msg = '';
if isempty(y), y = max(1, floor(Q/P + 1e-9)); if abs(Q/P-(y+1))<0.34 && Q/P-y>0.5, y=y+1; end; end
if srm, y = 1; lay = 2; end
if ~srm && mod(nph,2)==0, error('mk_winding: use an odd number of phases'); end
coils = 1:Q;
if lay==1
  if mod(y,2)==0 || mod(Q,2), w.ok=false; w.msg='single layer needs an odd coil span and even slots'; end
  coils = 1:2:Q;
end
W = zeros(nph,Q,2); w.coils = [];
for j = coils
  j2 = mod(j-1+y,Q)+1;
  if srm
    ph = mod(j-1,nph)+1; sgn = 1-2*mod(floor((j-1)/nph),2);
  else
    ang = mod(2*pi*p*(j-1)/Q, 2*pi);
    k = mod(floor(ang/(pi/nph)+1e-6), 2*nph);
    if mod(k,2)==0, ph=k/2+1; sgn=1; else, ph=mod((k-nph)/2,nph)+1; sgn=-1; end
  end
  if lay==2
    W(ph,j,2)=W(ph,j,2)+sgn; W(ph,j2,1)=W(ph,j2,1)-sgn;
  else
    W(ph,j,:)=W(ph,j,:)+sgn/2; W(ph,j2,:)=W(ph,j2,:)-sgn/2;
  end
  w.coils(end+1,:) = [j j2 ph sgn];
end
w.W=W; w.span=y; w.layers=lay; w.Q=Q; w.P=P; w.phases=nph;
th = 2*pi*((1:Q)-0.5)/Q;
S = reshape(sum(W,3),nph,Q);
tot = sum(sum(abs(W(1,:,:))));
fac = @(ph,h) (S(ph,:)*exp(1i*h*th(:)));
w.C = zeros(1,nph); for k=1:nph, w.C(k)=fac(k,p); end
w.kw1 = abs(w.C(1))/tot;
% every space harmonic, listed by mechanical order nu
w.nu = 1:max(5*p,2*Q); w.kwnu = zeros(size(w.nu));
for k=1:numel(w.nu), w.kwnu(k)=abs(fac(1,w.nu(k)))/tot; end
w.h = 1:2:19; w.kw = zeros(size(w.h)); for k=1:numel(w.h), w.kw(k)=abs(fac(1,p*w.h(k)))/tot; end
w.q = Q/(P*nph); w.gcd = gcd(Q,P); w.lcm = lcm(Q,P);
w.coils_per_phase = size(w.coils,1)/nph;
if ~srm
  bal = max(abs(abs(w.C)-abs(w.C(1)))) < 1e-6*max(1,abs(w.C(1)));
  for k=2:nph
    bal = bal && abs(exp(1i*(angle(w.C(k))-angle(w.C(1))-2*pi*(k-1)/nph))-1) < 1e-6;
  end
  if ~bal || w.kw1 < 1e-6, w.ok=false; w.msg='unbalanced: phases are not equal and evenly spaced'; end
end
% unbalanced magnetic pull appears when slots and poles share no symmetry
w.pull = w.gcd < 2;
end

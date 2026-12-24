function [Ms,info]=mk_slices(m)
% MK_SLICES  Meshes for every cylindrical (axial) or skew (radial) slice.
n=max(1,round(m.nslice)); if strcmp(m.type,'axial')==0 && m.skew==0, n=1; end
Ms=cell(1,n); off=((1:n)-(n+1)/2)/n*m.skew;
for k=1:n
  if strcmp(m.type,'axial')
    dr=(m.Do-m.Di)/2/n; Ms{k}=mk_mesh(m,m.Di/2+(k-.5)*dr,dr,off(k));
  else, Ms{k}=mk_mesh(m,[],m.L/n,off(k)); end
end
info.n=n;
end

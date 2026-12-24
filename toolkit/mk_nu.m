function [nu,dnu]=mk_nu(mat,B2)
% MK_NU  Reluctivity and its slope d(nu)/d(B^2) for a steel, by table look-up.
persistent T
key=['s' strrep(mat,'-','_')]; key(key=='.')='_';
if ~isfield(T,key)
  d=mk_materials(mat); mu0=4e-7*pi; b=linspace(0,sqrt(9),4000)'; H=zeros(size(b)); in=b<=d.B(end);
  H(in)=interp1(d.B,d.H,b(in),'pchip'); H(~in)=d.H(end)+(b(~in)-d.B(end))/mu0;
  n=H./max(b,1e-9); n(1)=n(2); lo=b<0.05; n(lo)=n(find(~lo,1));   % flat start keeps Newton stable
  q=linspace(0,9,9001)'; tab=interp1(b.^2,n,q); T.(key)=[tab [diff(tab);0]/(q(2)-q(1))];
end
q=min(B2,8.99)*1000; i=floor(q); f=q-i; tb=T.(key);
nu=tb(i+1,1).*(1-f)+tb(i+2,1).*f; dnu=tb(i+1,2);
end

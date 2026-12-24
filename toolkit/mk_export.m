function f=mk_export(m,name,r)
% MK_EXPORT  Save the design for other programs.
%   mk_export(m,'mymotor')      DXF outline + STL solids (stator, rotor, magnets)
%   mk_export(m,'mymotor',r)    also CSV waveforms and a MAT file
%   mk_export(mp,'mymotor')     Id/Iq tables from mk_maps as CSV + MAT
f={}; if isfield(m,'lamd')
  fid=fopen([name '_dq.csv'],'w'); fprintf(fid,'id_A,iq_A,lambda_d_Wb,lambda_q_Wb,torque_Nm\n'); for a=1:numel(m.id), for b=1:numel(m.iq), fprintf(fid,'%.6g,%.6g,%.6g,%.6g,%.6g\n',m.id(a),m.iq(b),m.lamd(a,b),m.lamq(a,b),m.T(a,b)); end, end
  fclose(fid); map=m; save([name '_dq.mat'],'map','-v7'); f={[name '_dq.csv'],[name '_dq.mat']}; return; end %#ok<NASGU>
ax=strcmp(m.type,'axial'); M=mk_mesh(m); N=M.Ns; W=N*M.t;
if ax, R=linspace(m.Di/2,m.Do/2,7); else, R=0; end %#ok<*AGROW>
sets={'stator',M.reg==1;'rotor',M.reg==5;'magnets',M.reg==4}; Md={}; if ax, for q=1:numel(R), Md{q}=mk_mesh(m,R(q),1,0,M.cts); end, end
segs=[];
for a=1:3
  e=find(sets{a,2}); if isempty(e), continue; end
  % orient every triangle the same way so solids have outward faces
  dA=(M.x(e,2)-M.x(e,1)).*(M.y(e,3)-M.y(e,1))-(M.x(e,3)-M.x(e,1)).*(M.y(e,2)-M.y(e,1)); fl=xor(dA<0,ax); ord=repmat([1 2 3],numel(e),1); ord(fl,:)=repmat([1 3 2],sum(fl),1); ord=repmat(ord,M.t,1);
  T=numel(e); id=M.il(e,:)+1e4*M.rot(e); c=M.ic(e,:); tri=[]; cc=[];
  for k=0:M.t-1, tri=[tri;id]; cc=[cc;c+k*N]; end
  nt=size(ord,1); rw=repmat((1:nt)',1,3); ix=sub2ind(size(tri),rw,ord); tri=tri(ix); cc=cc(ix); node=(tri-1)*W+mod(cc-1,W)+1; lin=repmat(e,M.t,1); sec=kron((0:M.t-1)',ones(T,1));
  % boundary edges belong to exactly one triangle of the part
  E=[node(:,[1 2]);node(:,[2 3]);node(:,[3 1])]; co=[1 2;2 3;3 1]; tg=[(1:size(node,1))';(1:size(node,1))';(1:size(node,1))']; wh=kron((1:3)',ones(size(node,1),1)); oc=@(tr,c) ord(sub2ind(size(ord),tr,c));
  key=min(E,[],2)*1e8+max(E,[],2); [ks,o]=sort(key); u=[true;diff(ks)~=0]; g=cumsum(u); cnt=accumarray(g,1); b=o(cnt(g)==1);
  P=@(tr,cn_,q) pos(M,Md,ax,lin(tr),sec(tr),oc(tr,cn_),q,R);
  a1=P(tg(b),co(wh(b),1),1); a2=P(tg(b),co(wh(b),2),1);
  if ax, segs=[segs;pos2(M,lin(tg(b)),sec(tg(b)),oc(tg(b),co(wh(b),1))) pos2(M,lin(tg(b)),sec(tg(b)),oc(tg(b),co(wh(b),2)))]; else, segs=[segs;a1(:,1:2) a2(:,1:2)]; end
  F=zeros(0,9); one=(1:size(node,1))'; v=@(q) [P(one,1+0*one,q) P(one,2+0*one,q) P(one,3+0*one,q)]; nq=max(2,numel(R)*ax);
  v1=v(1); F=[F;v1(:,[1 2 3 7 8 9 4 5 6]);v(nq)]; for q=1:nq-1, p1=P(tg(b),co(wh(b),1),q); p2=P(tg(b),co(wh(b),2),q); p3=P(tg(b),co(wh(b),2),q+1); p4=P(tg(b),co(wh(b),1),q+1); F=[F;p1 p2 p3;p1 p3 p4]; end
  s=~strcmp(m.topology,'SR') && ax; if s, y0=0; if strcmp(m.topology,'RSR'), y0=max(M.y(:))*1e3; else, y0=min(M.y(:))*1e3; end; F=F(~all(abs(F(:,[3 6 9])-y0)<1e-6,2),:); H=F(:,[1 2 3 7 8 9 4 5 6]); H(:,[3 6 9])=2*y0-H(:,[3 6 9]); F=[F;H]; end
  fn=[name '_' sets{a,1} '.stl']; stl(fn,F,sets{a,1}); f{end+1}=fn;
end
fn=[name '.dxf']; fid=fopen(fn,'w'); fprintf(fid,'0\nSECTION\n2\nENTITIES\n'); fprintf(fid,'0\nLINE\n8\n0\n10\n%.5f\n20\n%.5f\n11\n%.5f\n21\n%.5f\n',segs'); fprintf(fid,'0\nENDSEC\n0\nEOF\n'); fclose(fid); f{end+1}=fn;
if nargin>2 && ~isempty(r)
  fid=fopen([name '_waveforms.csv'],'w'); fprintf(fid,'elec_deg,torque_Nm'); for j=1:m.phases, fprintf(fid,',i%d_A,lambda%d_Wb,emf%d_V,v%d_V',j,j,j,j); end; fprintf(fid,'\n');
  for h=[1 -1], for k=1:r.n, fprintf(fid,'%.4f,%.6g',(k-1)*180/r.n+(h<0)*180,r.T(k)); for j=1:m.phases, fprintf(fid,',%.6g,%.6g,%.6g,%.6g',h*r.i(j,k),h*r.lambda(j,k),h*r.emf(j,k),h*r.v(j,k)); end; fprintf(fid,'\n'); end, end; fclose(fid);
  motor=m; result=rmfield(r,{'gapM','gapB','gapA'}); save([name '.mat'],'motor','result','-v7'); f=[f {[name '_waveforms.csv'],[name '.mat']}]; %#ok<NASGU>
end
end
function p=pos(M,Md,ax,e,k,c,q,R)
i=sub2ind(size(M.x),e,c); T=2*pi/M.t;
if ax, X=Md{q}; th=-X.x(i)*1e3/R(q)+k*T; p=[R(q)*cos(th) R(q)*sin(th) X.y(i)*1e3];
else, a=k*T; x=M.x(i)*1e3; y=M.y(i)*1e3; p=[x.*cos(a)-y.*sin(a) x.*sin(a)+y.*cos(a) (q>1)*M.L*1e3*ones(size(x))]; end
end
function p=pos2(M,e,k,c)
i=sub2ind(size(M.x),e,c); p=[(-M.x(i)+k*2*pi/M.t*M.R)*1e3 M.y(i)*1e3];
end
function stl(fn,F,nm) %#ok<INUSD>
a=F(:,4:6)-F(:,1:3); b=F(:,7:9)-F(:,1:3); n=[a(:,2).*b(:,3)-a(:,3).*b(:,2) a(:,3).*b(:,1)-a(:,1).*b(:,3) a(:,1).*b(:,2)-a(:,2).*b(:,1)]; l=sqrt(sum(n.^2,2)); g=l>1e-9; F=F(g,:); n=n(g,:)./[l(g) l(g) l(g)];
fid=fopen(fn,'w','ieee-le'); h=zeros(1,80,'uint8'); fwrite(fid,h,'uint8'); fwrite(fid,size(F,1),'uint32'); D=single([n F])'; B=reshape(typecast(D(:),'uint8'),48,[]); B=[B;zeros(2,size(F,1),'uint8')]; fwrite(fid,B(:),'uint8'); fclose(fid);
end

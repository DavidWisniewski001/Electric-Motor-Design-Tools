function mk_plot_field(m,r,what)
% MK_PLOT_FIELD  Cross-section picture. what: 'B' (default), 'geometry', 'J', 'loss'
%   r comes from mk_run; give [] to draw the geometry only.
if nargin<3, what='B'; end
if nargin<2 || isempty(r), M=mk_mesh(m); what='geometry'; k=0; A=[]; s.B2=0*M.area; else, M=r.gapM; s=r.gapB; k=s.k; A=r.gapA; end
nrep=M.t; if M.ax, nrep=min(M.t,max(1,ceil(2/M.Ps))); end; T=2*pi/M.t; x=M.x; y=M.y; rt=M.rot; th=k*M.colw; cla; hold on;
col=[.72 .75 .78;.85 .52 .25;1 1 1;.75 .2 .2;.6 .63 .68;.9 .6 .3]; V=s.B2; isc=true;
switch what
  case 'B', C=sqrt(V); lab='Flux density (T)'; case 'J', C=s.J*1e-6; if isfield(s,'Jmag'), C=C+s.Jmag*1e-6; end; lab='Current density (A/mm^2)';
  case 'loss', fe=mk_materials(m.steel); C=zeros(size(V)); e=M.reg==1; C(e)=fe.kh*r.f*V(e)+fe.kc*r.f^2*V(e); lab='Stator iron loss estimate (W/kg)';
  otherwise, isc=false; end
for j=0:nrep-1
  X=x; Y=y; if M.ax, X(rt,:)=x(rt,:)-M.R*th; X=X-j*M.R*T;
  else, a=j*T+th*rt; a=repmat(a,1,3); X=x.*cos(a)-y.*sin(a); Y=x.*sin(a)+y.*cos(a); end
  if isc, keep=M.reg~=3 | strcmp(what,'B'); c=C(keep); patch('xdata',X(keep,:)'*1e3,'ydata',Y(keep,:)'*1e3,'cdata',repmat(c',3,1),'facecolor','flat','edgecolor','none');
  else, for q=[1 2 5 6], e=M.reg==q; if any(e), patch(X(e,:)'*1e3,Y(e,:)'*1e3,col(q,:),'edgecolor','none'); end, end
    % magnets coloured by which way they push flux
    sg=sum(M.md.*M.er,2)*M.per^j; if strcmp(m.rotor,'spoke'), sg=(M.md(:,2).*cos(M.tc)-M.md(:,1).*sin(M.tc))*(1-2*M.ax)*M.per^j; end
    e=M.reg==4&sg>=0; if any(e), patch(X(e,:)'*1e3,Y(e,:)'*1e3,[.78 .22 .2],'edgecolor','none'); end; e=M.reg==4&sg<0; if any(e), patch(X(e,:)'*1e3,Y(e,:)'*1e3,[.2 .38 .72],'edgecolor','none'); end, end
  [ex,ey]=outline(M,X,Y); plot(ex*1e3,ey*1e3,'k-','linewidth',.6);
  if ~isempty(A) && isc && strcmp(what,'B')
    Ae=A(s.cn).*s.sn*M.per^j; lv=linspace(-1,1,20)*max(abs(A)); [cx,cy]=lines3(X,Y,Ae,lv); plot(cx*1e3,cy*1e3,'-','color',[1 1 1],'linewidth',.5); end
end
hold off; axis equal; axis tight; axis off;
if isc, colormap(ramp()); if strcmp(what,'B'), caxis([0 2.2]); end; h=colorbar; ylabel(h,lab); end %#ok<CAXIS>
title(sprintf('%s: %d slots, %d poles',strrep(m.name,'_',' '),m.slots,m.poles));
end
function [ex,ey]=outline(M,X,Y)
N=M.Ns+1; id=(M.il-1)*N+M.ic+M.rot*0; id(~M.rot,:)=id(~M.rot,:)+1e6; key=M.reg+10*M.mid+1000*M.slot; E=[id(:,[1 2]);id(:,[2 3]);id(:,[3 1])]; xx=[X(:,[1 2]);X(:,[2 3]);X(:,[3 1])]; yy=[Y(:,[1 2]);Y(:,[2 3]);Y(:,[3 1])]; K=[key;key;key];
[E,i]=sort(E,2); e1=E(:,1)*1e7+E(:,2); [e1,o]=sort(e1); K=K(o); xx=xx(o,:); yy=yy(o,:); d=find(e1(1:end-1)==e1(2:end) & K(1:end-1)~=K(2:end)); ex=[xx(d,:) nan(numel(d),1)]'; ey=[yy(d,:) nan(numel(d),1)]'; ex=ex(:); ey=ey(:);
end
function [cx,cy]=lines3(X,Y,A,lv)
cx=[]; cy=[]; for v=lv
  D=A-v; e=find(min(D,[],2)<0 & max(D,[],2)>0); if isempty(e), continue; end; P=nan(numel(e),2,2); n=zeros(numel(e),1);
  for q=[1 2 3;2 3 1], a=D(e,q(1)); b=D(e,q(2)); h=(a<0)~=(b<0); t=a./(a-b); px=X(e,q(1))+t.*(X(e,q(2))-X(e,q(1))); py=Y(e,q(1))+t.*(Y(e,q(2))-Y(e,q(1)));
    f=find(h&n<2); n(f)=n(f)+1; P(sub2ind(size(P),f,n(f),ones(size(f))))=px(f); P(sub2ind(size(P),f,n(f),2*ones(size(f))))=py(f); end
  z=[P(:,:,1) nan(numel(e),1)]'; cx=[cx;z(:)]; z=[P(:,:,2) nan(numel(e),1)]'; cy=[cy;z(:)]; end %#ok<AGROW>
end
function c=ramp()
k=[.10 .13 .30;.16 .35 .58;.20 .60 .62;.62 .78 .45;.97 .80 .32;.93 .45 .20;.70 .10 .15]; c=interp1(linspace(0,1,7),k,linspace(0,1,128));
end

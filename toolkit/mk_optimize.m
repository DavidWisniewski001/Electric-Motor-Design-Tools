function r=mk_optimize(fun,lb,ub,varargin)
% MK_OPTIMIZE  Multi-objective design search with few field solutions.
%   r = mk_optimize(@(x) myobj(x), lb, ub, 'init',24,'iter',8,'batch',4)
% fun returns [f, g]: f = objectives to MINIMISE, g = constraints (<= 0 is OK).
% Steps: Latin-hypercube start -> Gaussian-process model of every output ->
% NSGA-II on the model -> run the candidates most likely to improve -> repeat.
% r.X, r.F, r.G all designs; r.pareto indexes the best trade-offs.
% 'parallel',true uses parfor in MATLAB, or the "parallel" package in Octave.
o=struct('init',[],'iter',8,'batch',4,'pop',60,'gen',40,'seed',1,'parallel',false,'verbose',true,'X0',[]);
for k=1:2:numel(varargin), if ~isfield(o,varargin{k}), error('mk_optimize: unknown option %s',varargin{k}); end; o.(varargin{k})=varargin{k+1}; end
lb=lb(:)'; ub=ub(:)'; nv=numel(lb); if isempty(o.init), o.init=max(10,6*nv); end
if exist('OCTAVE_VERSION','builtin'), rand('seed',o.seed); else, rng(o.seed); end %#ok<RAND>
U=lhs(o.init,nv); if ~isempty(o.X0), U=[bsxfun(@rdivide,bsxfun(@minus,o.X0,lb),ub-lb);U]; end
[F,G]=evalall(fun,U,lb,ub,o.parallel); r.hist=[];
for it=1:o.iter
  ok=all(isfinite([F G]),2); if sum(ok)<3, error('mk_optimize: almost every design failed, check the bounds'); end
  gpm=cell(1,size(F,2)+size(G,2)); Y=[F G]; for k=1:numel(gpm), gpm{k}=gpfit(U(ok,:),Y(ok,k)); end
  fz=double(~ok); if any(fz), gpm{end+1}=gpfit(U,fz-.5); end %#ok<AGROW>
  nf=size(F,2); feas=ok; if ~isempty(G), feas=ok & all(G<=1e-9,2); end; idx=find(feas); P=[]; if ~isempty(idx), P=F(idx(front(F(idx,:))),:); end
  C=nsga2(gpm,nf,nv,o,U(ok,:));
  % rank candidates by chance of beating the present Pareto front and being feasible
  n=size(C,1); mu=zeros(n,numel(gpm)); sd=mu; for k=1:numel(gpm), [mu(:,k),sd(:,k)]=gppred(gpm{k},C); end
  pf=ones(n,1); for k=nf+1:numel(gpm), pf=pf.*cdfn(-mu(:,k)./sd(:,k)); end
  pi_=ones(n,1); for j=1:size(P,1), dom=ones(n,1); for k=1:nf, rg=max(1e-9,max(F(ok,k))-min(F(ok,k))); dom=dom.*cdfn((mu(:,k)-P(j,k)+.002*rg)./sd(:,k)); end; pi_=min(pi_,1-dom); end
  sc=pi_.*pf; pick=[]; for b=1:o.batch
    d=min(dist(C,[U;C(pick,:)]),[],2); s2=sc.*(d>.02); s2(pick)=-1; [v,j]=max(s2); if v<=0, break; end; pick(end+1)=j; sc=sc.*min(1,.2+dist(C,C(j,:))/.25); end %#ok<AGROW>
  if numel(pick)<o.batch, extra=lhs(o.batch-numel(pick),nv); else, extra=[]; end
  Un=[C(pick,:);extra]; [f,g]=evalall(fun,Un,lb,ub,o.parallel); if ~isempty(G)&&isempty(g), g=nan(size(f,1),size(G,2)); end
  if size(f,2)<nf, f=nan(size(Un,1),nf); end; if size(g,2)<size(G,2), g=nan(size(Un,1),size(G,2)); end
  U=[U;Un]; F=[F;f]; G=[G;g]; %#ok<AGROW>
  if o.verbose, fprintf('  round %d: %d designs tried, %d on the front\n',it,size(U,1),size(P,1)); end
end
r.X=bsxfun(@plus,lb,bsxfun(@times,U,ub-lb)); r.F=F; r.G=G; ok=all(isfinite(F),2); if ~isempty(G), ok=ok & all(G<=1e-9,2); end
r.feasible=ok; i=find(ok); r.pareto=[]; if ~isempty(i), r.pareto=i(front(F(i,:))); [~,j]=sort(F(r.pareto,1)); r.pareto=r.pareto(j); end
end

function U=lhs(n,d), U=zeros(n,d); for k=1:d, [~,p]=sort(rand(n,1)); U(:,k)=(p-rand(n,1))/n; end, end
function [F,G]=evalall(fun,U,lb,ub,par)
n=size(U,1); f=cell(n,1); g=cell(n,1); isoct=exist('OCTAVE_VERSION','builtin')>0; X=cell(n,1); for i=1:n, X{i}=lb+U(i,:).*(ub-lb); end
if par && isoct && exist('parcellfun','file')
  [f,g]=parcellfun(nproc,@(x) safe(fun,x),X,'UniformOutput',false,'VerboseLevel',0);
elseif par && ~isoct, parfor i=1:n, [f{i},g{i}]=safe(fun,X{i}); end
else, for i=1:n, [f{i},g{i}]=safe(fun,X{i}); end, end
nf=max(cellfun(@numel,f)); ng=max(cellfun(@numel,g)); F=nan(n,nf); G=nan(n,ng);
for i=1:n, if ~isempty(f{i}), F(i,:)=f{i}(:)'; if ng>0, G(i,:)=g{i}(:)'; end, end, end
end
function [f,g]=safe(fun,x)
% designs that cannot be built are recorded as failures, real bugs still stop the run
f=[]; g=[];
try
  [f,g]=fun(x);
catch err
  if isempty(strfind(err.message,'mk_')), rethrow(err); end %#ok<STREMP>
end
end
function p=cdfn(x), p=.5*erfc(-x/sqrt(2)); end
function D=dist(A,B), D=sqrt(max(0,bsxfun(@plus,sum(A.^2,2),sum(B.^2,2)')-2*A*B')); end
function g=gpfit(X,y)
g.X=X; g.m=mean(y); g.s=std(y)+1e-12; z=(y-g.m)/g.s; n=numel(z); D2=dist(X,X).^2; best=inf;
for l=[.15 .25 .4 .6 .9 1.4 2.2]*sqrt(size(X,2)/2), for nz=[1e-6 1e-4 1e-2]
  K=exp(-D2/2/l^2)+nz*eye(n); [R,p]=chol(K); if p, continue; end; a=R\(R'\z); v=max(z'*a/n,1e-12); nl=n/2*log(v)+sum(log(diag(R)));
  if nl<best, best=nl; g.l=l; g.R=R; g.a=a; g.v=v; end, end, end
end
function [mu,sd]=gppred(g,X)
k=exp(-dist(X,g.X).^2/2/g.l^2); mu=g.m+g.s*k*g.a; q=k/g.R; sd=g.s*sqrt(max(1e-10,g.v*(1-sum(q.^2,2))));
end
function i=front(F), i=find(rnk(F,zeros(size(F,1),1))==1); end
function r=rnk(F,cv)
n=size(F,1); D=false(n); for j=1:n
  le=all(bsxfun(@ge,F,F(j,:)),2)&any(bsxfun(@gt,F,F(j,:)),2); D(:,j)=(cv(j)<cv&~(cv==0&cv(j)==0))|(cv==cv(j)&le); end   % D(i,j): j beats i
r=zeros(n,1); lv=0; left=true(n,1); while any(left), lv=lv+1; f=left & ~any(D(:,left),2); if ~any(f), f=left; end; r(f)=lv; left(f)=false; end
end
function c=crowd(F,r)
c=zeros(size(r)); for l=1:max(r), i=find(r==l); for k=1:size(F,2), [s,o]=sort(F(i,k)); w=max(s(end)-s(1),1e-12); c(i(o([1 end])))=inf; if numel(i)>2, c(i(o(2:end-1)))=c(i(o(2:end-1)))+(s(3:end)-s(1:end-2))/w; end, end, end
end
function [F,cv]=model(gpm,nf,X)
F=zeros(size(X,1),nf); cv=zeros(size(X,1),1); for k=1:numel(gpm), m=gppred(gpm{k},X); if k<=nf, F(:,k)=m; else, cv=cv+max(0,m)/gpm{k}.s; end, end
end
function X=nsga2(gpm,nf,nv,o,X0)
N=o.pop; X=[X0(1:min(end,round(N/2)),:);lhs(N,nv)]; X=X(1:N,:); [F,cv]=model(gpm,nf,X); r=rnk(F,cv); c=crowd(F,r);
for gen=1:o.gen
  a=ceil(rand(N,1)*N); b=ceil(rand(N,1)*N); w=a; sw=r(b)<r(a)|(r(b)==r(a)&c(b)>c(a)); w(sw)=b(sw); P=X(w,:); Q=P(randperm(N),:);
  u=rand(N,nv); be=(2*u).^(1/16); h=u>.5; be(h)=(1./(2*(1-u(h)))).^(1/16); be(rand(N,nv)>.9)=1; C=.5*((1+be).*P+(1-be).*Q);
  mu=rand(N,nv)<1/nv; e=rand(N,nv); d=(2*e).^(1/21)-1; h=e>.5; d(h)=1-(2*(1-e(h))).^(1/21); C=min(1,max(0,C+mu.*d));
  Z=[X;C]; [Fz,cz]=model(gpm,nf,Z); r=rnk(Fz,cz); c=crowd(Fz,r); [~,i]=sortrows([r -c]); i=i(1:N); X=Z(i,:); r=r(i); c=c(i);
end
end

function [cn,sn]=mk_conn(M,k)
% MK_CONN  Element unknown numbers and signs with the rotor turned k columns.
N=M.Ns; cn=zeros(size(M.il)); sn=ones(size(M.il)); r=M.rot;
il=M.il(r,:); ic=M.ic(r,:)-1; mid=il==1; ic(mid)=ic(mid)+k;
wr=floor(ic/N); c=ic-wr*N+1; nn=(il-2)*N+c; nn(mid)=(M.nr-1)*N+c(mid);
cn(r,:)=nn; if M.per<0, sn(r,:)=1-2*mod(wr,2); end
il=M.il(~r,:); ic=M.ic(~r,:)-1; wr=floor(ic/N); c=ic-wr*N+1;
cn(~r,:)=(M.nr-1)*N+(il-1)*N+c; if M.per<0, sn(~r,:)=1-2*mod(wr,2); end
end

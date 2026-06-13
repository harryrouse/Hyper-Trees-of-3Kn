clear
clc
close

n=6;

fprintf('The number "n" of vertices is:') 
 disp(n)
% % % % % % % % % % % % % STEP 1 % % % % % % % %
% % % % % % % % % % % % % % % % % % % % % % % % % 
% % We compute the set HyperEdgeOf3Kn of hyperedges of complete 
% % 3-uniform hypergraph K^3_n on n vertices, 
% % We compute the set SubHyperGraphs3Kn of all the 3-uniform sub-hypergraphs 
% % H of  K^3_n such that $|E(H)|=\binom{n-1}{2}$, and 
% % We compute the set Permn  of permutations of the vector v=[1:n]

v=[1:n]; %set of vertices of K^3_n 

HyperEdgeOf3Kn = nchoosek(v,3);% the set of hyperedges of K^3_n

[r_HeKn, c_HeKn] = size(HyperEdgeOf3Kn); 
 fprintf('Number of hyper-edges of the complete 3-uniform hypergraph K^3_n is:') 
 disp(r_HeKn) % number of hyperedges of complete 
% % 3-uniform hypergraph K^3_n on n vertices.
r=nchoosek(n-1,2); % number of hyperedges in a hyper-tree

ww=[1:r_HeKn]; % the set of lables for 3-hyperedges

SubHyperGraphs3Kn=nchoosek(ww,r);  % the set  of all the 3-uniform sub-hypergraphs 
% % H of  K^3_n such that $|E(H)|=\binom{n-1}{2}$.

[r_SHyKn, c_SHyKn] = size(SubHyperGraphs3Kn);  % dimension of SubHyperGraphs3Kn

 fprintf('Number of 3-uniform sub-hypergraphs H of  K^3_n with binom{n-1}{2} hyper-edges is:') 
 disp(r_SHyKn) % number of 3-uniform sub-hypergraphs H of  K^3_n such 
% that $|E(H)|=\binom{n-1}{2}$,



% % % % % % % % % % % % %  STEP 2 % % % % % % % %
% % % % % % % % % % % % % % % % % % % % % % % % % 
% % We compute the set Permn  of permutations of the vector v=[1:n]
% % We compute the matrix PermSnToPermHyperKn corespondinng to the action of 
% % %  these permutation on the set of 3-hyperedges of K^3_n
% % % We compute the matrix SubHyperTypeKn of representatives 
% % % for the equivalence classes of the action of the symmetric group $S_n$ 
% % % on the set of $3$-uniform hypergraphs  with $n$ vertices and 
% % % $\binom{n-1}{2}$ hyperedges.


Permn=perms(v); %the set Permn  of permutations of the vector v=[1:n]

[r_per, c_per]=size(Permn);% size of the matrix Permn

PermSnToPermHyperKn=PermVToPermH(Permn,HyperEdgeOf3Kn);  % the matrix  
% % corespondinng to the action of Permn on the set of 
% % 3-hyperedges of K^3_n

[r_perHK, c_perHK] = size(PermSnToPermHyperKn);

[r_SubHyKn, c_SubHyKn] = size(SubHyperGraphs3Kn);

ZZT4=int16.empty(0,r);
cc=r_SubHyKn;
EE=SubHyperGraphs3Kn;

while ~(cc==0)
ww1=EE(1,1:r);
ZZT4=[ZZT4;ww1];
BB4=zeros(r_perHK,r);
for tt=1:r_perHK
pp1=PermSnToPermHyperKn(tt,1:c_perHK);
BB4(tt,1:r)=ActionHG(pp1,ww1,r);
end
EE=setdiff(EE,BB4,'rows','legacy');
[cc,dd]=size(EE);
end

SubHyperTypeKn=ZZT4;% Equivalence classes of $3$-uniform hypergraphs  with 
% % % $n$ vertices and $\binom{n-1}{2}$ hyperedges.
[r_SubHyType, c_SubHyType] = size(SubHyperTypeKn);

 fprintf('Number of equivalence classes of 3-uniform sub-hypergraphs H of  K^3_n with binom{n-1}{2} hyper-edges is:') 
 disp(r_SubHyType) % number of equivalnce classes of $3$-uniform hypergraphs  with 
% % % $n$ vertices and $\binom{n-1}{2}$ hyperedges.


% % % % % % % % % % % % % STEP 3 % % % % % % % %
% % % % % % % % % % % % % % % % % % % % % % % % % 
% % We sort out those hypergrpahs that do not have full 2-skeleton and
% % those whose Betti number are not zero

Edges=nchoosek(v,2);% set of edges (a,b) where 1\leq a<b\leq n
[r_ed, c_ed] = size(Edges);% size of Edges

ZZT5=int16.empty(0,r);

for tt=1:r_SubHyType
WW=PartitionToMatrix(SubHyperTypeKn(tt,1:r),r,HyperEdgeOf3Kn);

if IsHomogeneous(WW,n,r,Edges,r_ed)
    ZZT5=[ZZT5;SubHyperTypeKn(tt,1:r)];
end
end 
HomogeneousSubHyperTypeKn=ZZT5; %  Equivalence classes of homogeneous 
% % % $3$-uniform hypergraphs  with $n$ vertices and $\binom{n-1}{2}$ 
% % % hyperedges.

[r_HSubHyType, c_HSubHyType] = size(HomogeneousSubHyperTypeKn);

 fprintf('Number of homogeneous equivalence classes is:') 
 disp(r_HSubHyType) %  number of quivalence classes of homogeneous 
% % % $3$-uniform hypergraphs  with $n$ vertices and $\binom{n-1}{2}$ 
% % % hyperedges.

ZZT6=int16.empty(0,r);
for iii=1:r_HSubHyType
par=HomogeneousSubHyperTypeKn(iii,1:r);
AA=PartitionToBetti(par,r,HyperEdgeOf3Kn,Edges,r_ed);
% BB=AA*(transpose(AA));
if ((r-rank(AA))==0)
   ZZT6=[ZZT6;par];
end
end 


BettiZero3Kn=ZZT6;%  Equivalence classes of hyper-trees  with $n$ vertices
[r_bezKn, c_bezKn] = size(BettiZero3Kn);
 fprintf('Number of equivalence classes of hyper-trees is:') 
 disp(r_bezKn) % number of equivalnce classes of hyper-trees  with $n$ vertices


% % % % % % % % % % % % % STEP 4 % % % % % % % %
% % % % % % % % % % % % % % % % % % % % % % % % % 
% % Find the number of labeled hyper-trees with n vertices

f=factorial(n);


TotalSum=0;
for tt=1:r_bezKn
www=BettiZero3Kn(tt,1:c_bezKn);
sb=Stabilizer(www,PermSnToPermHyperKn,r_perHK,c_perHK,r);
TotalSum=TotalSum+(f/sb);
end 
 
fprintf('The number of labeled hyper-trees is:') 
 disp(TotalSum) % the number of labeled hyper-trees with n vertices






% % % % % % % % % % % % % % % % % % % % % % % % % % % % 
% % % % % % % % % % % % % FUNCTIONS % % % % % % % % % %
% % % % % % % % % % % % % % % % % % % % % % % % % % % % 

% % % % FUNCTIONS STEP 1
% % % % NONE 
% % % % 


% % % % FUNCTIONS STEP 2
% % % %

function ZZ=Action(sigma,ww)% action of the permutation sigma (1xn) on the hyperedge ww (1x3) of K^3_n
uu=[sigma(1,ww(1,1)), sigma(1,ww(1,2)), sigma(1,ww(1,3))];
ZZ=sort(uu);
end


function yy=FindRow(uu,HyEdKn,r_HyKn)% finds the row of HyEdKn in which we have the vector uu (i.e. the hyperedge coresponding to uu)
yy=0;
tty=true;
while (tty)&(yy < r_HyKn)
    yy=yy+1;
    if ((uu(1,1)==HyEdKn(yy,1))&(uu(1,2)==HyEdKn(yy,2))&(uu(1,3)==HyEdKn(yy,3)))
        tty=false; 
    end 
end 
end


function TTT=PermVToPermH(Perm_n,HyEdKn)% list all permutations of hyperedges induced by permutations of vertices
[r_HyKn, c_HyKn] = size(HyEdKn);
[r_per, c_per] = size(Perm_n);
TTT=zeros(r_per,r_HyKn);
for ii=1:r_per
    uuu=Perm_n(ii,1:c_per);
    for jj=1:r_HyKn
        vvv=HyEdKn(jj,1:c_HyKn);
     www=Action(uuu,vvv);
    TTT(ii,jj)=FindRow(www,HyEdKn,r_HyKn);
    end
end
end


function UU=ActionHG(pp1,ww1,r)% action of the permutation pp1 (1xNchose3) on the hyperGraph ww1 (1xr) 
uu=zeros(1,r);
for kk=1:r
uu(1,kk)=pp1(1,ww1(1,kk));
end
UU=sort(uu);
end

% % % % FUNCTIONS STEP 3
% % % %


function ZZ2=PartitionToMatrix(par,r,HyEdKn)% constructs a rx3 matrix associated to the hypergraph par (1xr)
ZZ2=zeros(r,3);
for ss=1:r
ZZ2(ss,1:3)=HyEdKn(par(1,ss),1:3);
end
end



function ttt=IsHomogeneous(ww,n,r,Edges,r_ed)% decides if the hypergraph associated to the vector ww (rx3) is homegeneous or not
ttt=true;
Test1=zeros(1,n);
for ii=1:n
    if ismember([ii],ww)
        Test1(1,ii)=1;
    end
end
if ismember([0],Test1)
    ttt=false;
end

Test2=zeros(1,r_ed);
for jj=1:r_ed
    for kk=1:r
    if all(ismember(Edges(jj,1:2),ww(kk,1:3)))
        Test2(1,jj)=1;
    end
    end
end

if ismember([0],Test2)
    ttt=false;
end

end


function CC=PartitionToBetti(par,r,HyEdKn,Edges,r_ed)% computes the matrix that gives the second Betti number of a hypergraph 
CC=zeros(r,r_ed);
for iii=1:r
    vv=HyEdKn(par(1,iii),1:3);
    v12=[vv(1,1),vv(1,2)];
    v13=[vv(1,1),vv(1,3)];
    v23=[vv(1,2),vv(1,3)];
    CC(iii,FindRowEdge(v12,Edges,r_ed))=1;
    CC(iii,FindRowEdge(v13,Edges,r_ed))=-1;
    CC(iii,FindRowEdge(v23,Edges,r_ed))=1;
end
end


function yy=FindRowEdge(uu,Edge,r_ed)% finds the row of HeEdKn in which we have the vector uu
yy=0;
tty=true;
while (tty)&(yy < r_ed)
    yy=yy+1;
    if ((uu(1,1)==Edge(yy,1))&(uu(1,2)==Edge(yy,2)))
        tty=false; 
    end 
end 
end


% % % % FUNCTIONS STEP 4
% % % %

function Stab=Stabilizer(www,PermHyperKn,r_perHK,c_perHK,r)% finds the size of the stabiliser of www
Stab=0;
for jj=1:r_perHK
    pp2=PermHyperKn(jj,1:c_perHK);
    www2=ActionHG(pp2,www,r);
if www2(1,1:r)==www(1,1:r)
    Stab=Stab+1; 
end
end
end

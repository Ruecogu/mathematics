out="hemisphere.txt";If[FileExistsQ[out],Quit[2]];
$HistoryLength=0; $IterationLimit=10000000;
log[v___]:=PutAppend[{Round[SessionTime[],.01],v},out];
ok[tag_,test_]:=If[TrueQ[test],log[tag,True],log["FAIL",tag,Short[test,3]];Quit[3]];
zero[expr_]:=And@@(TrueQ[Together[#]===0]&/@Flatten[{expr}]);
log[$Version];

(* Geometry. Variables m,h are mu and plane distance. *)
tri={{1,x1,y1},{1,x2,y2},{1,x3,y3}};
mon[q_]:=Times@@Map[Switch[#, {0,0},ar,{1,0},mr,{2,0},sr,{0,2},tr,_,0]&,Partition[First[q],2]] Last[q];
sqint=Total[mon/@CoefficientRules[Expand[Det[tri]^2],{x1,y1,x2,y2,x3,y3}]];
pref=Together[2 Pi/(2 Pi/3)^4];
ok["moment determinant and normalization",zero[{sqint-6 tr (ar sr-mr^2),pref-81/(8 Pi^3)}]];
(* x=radius Cos[v], chord half length = radius Sin[v] *)
mom={rad^2 (v-Sin[v] Cos[v]),2 rad^3 Sin[v]^3/3,rad^4 (v-Sin[4 v]/4)/4,
 rad^4 (v/4-Sin[2 v]/6+Sin[4 v]/48)};
(* T primitive integral of 2/3 Sin[v]^4 = v/4-Sin[2v]/6+Sin[4v]/48 *)

ok["chord primitives",TrueQ[FullSimplify[D[mom,v]=={2 rad^2 Sin[v]^2,2 rad^3 Cos[v] Sin[v]^2,2 rad^4 Cos[v]^2 Sin[v]^2,2 rad^4 Sin[v]^4/3}]]&&zero[mom/.v->0]];
seg[xx_,vv_,dd_,rr_]:={xx vv+dd rr,2 rr^3/3,(xx^2 vv-dd rr (xx-2 dd^2))/4,(3 xx^2 vv+dd rr (5 xx-2 dd^2))/12};
dif=TrigExpand[mom]/.{Sin[v]->r/rad,Cos[v]->-d/rad};
ok["segment identities",zero[(dif-seg[rad^2,v,d,r])/.rad->Sqrt[r^2+d^2]]];
pol=1/2+h^2-h^4/6; xx=1-h^2; ss=1-m^2;
cap=2 Pi Integrate[(q-h)(1-q^2),{q,h,1}];
ok["full ball and positive cap",zero[{cap+4 Pi h/3-Pi pol,cap+2 Pi h/3-m Pi/4-Pi (pol-2 h/3-m/4)}]];
betaInt[f_,b_]:=Total[Map[Last[#] Beta[(First[First[#]]+1)/2,b+1]/2&,CoefficientRules[Expand[f],{h}]]];
fCap=FullSimplify[pref Pi^4/16 (betaInt[pol-2 h/3-h^2/8,5]-betaInt[pol-2 h/3,11/2])];
log["Fcap",fCap]; ok["cap integral",zero[fCap-81 Pi/128 (55229/270270-8415 Pi/131072)]];
(* ODE certification also checks the junction, independently of the wedge *)
dh[f_]:=D[f,h]-h/k D[f,k]+m/(xx k) D[f,aa]+m h/(xx k) D[f,bb]+D[f,cc]/k;
on[f_]:=Together[f/.k->Sqrt[ss-h^2]];
jfun[e_]:=pol (Pi/2+e aa)-e (m cc/2+4 h bb/3-h^3 m k/(6 ss));
jone=dh[jfun[1]]; slope=D[pol,h] (Pi/2+aa)-4 bb/3+2 h^2 m k/(3 ss);
ok["angle derivatives",zero[on/@{dh[ArcTan[h m/k]]-m/(xx k),dh[ArcTan[m/k]]-m h/(xx k),dh[ArcTan[h/k]]-1/k}]];
ok["distance ODE",zero[on/@Join[{jone-slope,jfun[1]+jfun[-1]-Pi pol},
 Table[dh[dh[jfun[e]]]-2 (xx (Pi/2+e aa)+e m h k/ss),{e,{-1,1}}]]]];
ok["distance data",zero[({jfun[1]-Pi/4,slope+4 ArcSin[m]/3}/.{h->0,aa->0,cc->0,bb->ArcSin[m]})]&&zero[({jfun[1]-Pi (pol-2 h/3-m/4),slope-Pi (D[pol,h]-2/3)}/.{k->0,aa->Pi/2,bb->Pi/2,cc->Pi/2})]];
ok["wrong sign and missing s detected",And@@(on[dh[dh[#]]]=!=0&/@{-2 h^3 m k/(6 ss),h^3 m k/(6 ss)(1/Sqrt[ss]-1)})];
log["GEOMETRY DONE"];
(* Clear the common denominator first, using real moments, not imaginary multiples. *)
den=1+y^2; mn=1-y^2; sn=2 y;
st=(z+1/z)/2; ct=I (z-1/z)/2; hn=sn st; kn=sn ct;
alpha={0,y,-y,1/y,-1/y}; mat={{0,1,1,-1,-1},{0,1,-1,-1,1},{1,0,0,0,0}};
vert={-2/y,0,0};
rat={(kn+I hn mn/den)/(kn-I hn mn/den),(kn+I mn)/(kn-I mn),I z};
ok["total logarithmic differential",And@@Table[zero[Table[D[r,vv]/r,{r,rat}]-mat.Table[D[z-u,vv]/(z-u),{u,alpha}]-If[vv===y,vert,0]],{vv,{y,z}}]];
piece[e_]:=Module[{xn,ang,segm,jn,wn},
 xn=Expand[den^2-hn^2];ang=(p+e a1/2)/I;
 segm=Expand/@seg[xn,ang,e mn st,den ct];
 jn=Expand[(den^4/2+den^2 hn^2-hn^4/6) ang-e (mn den^3 a3/(2 I)+2 hn den^3 a2/(3 I)-hn mn kn st^2 den/6)];
 wn=Expand[segm[[4]] Expand[segm[[1]] segm[[3]]-segm[[2]]^2]];
 Expand[Expand[4 y sn (ct/I) jn] wn]];
ok["Jacobian z and y",zero[{z D[hn,z]-sn ct/I,D[mn/den,y]+4 y/den^2}]];
raw=Expand[z^16 (piece[1]+piece[-1])];
ok["cleared Laurent polynomial",PolynomialQ[raw,{z,y,p,a1,a2,a3}]];
log["degree z span",MinMax[First/@(First/@CoefficientRules[raw,{z}])]-16];
pow[x_,n_]:=If[n===0,1,x^n];
end[mv_,top_]:=If[top,2^(mv[[1]]+mv[[2]]) p^Total[mv],If[mv[[1]]+mv[[3]]>0,0,bt^mv[[2]]]];
aux[n_,j_,mv_]:=aux[n,j,mv]=If[j==1,arc[n,mv],
 With[{al=alpha[[j]]},al^n ff[j,mv]+Sign[n] Total[Table[al^(n-dg) arc[dg,mv],{dg,Min[0,n]+1,Max[0,n]}]]]];
arc[0,mv_]:=ff[1,mv];
arc[n_,mv_]:=arc[n,mv]=Expand[(end[mv,True]-(-I)^n end[mv,False]-
 Total[Flatten[Table[If[mv[[ii]] mat[[ii,jj]]==0,0,mv[[ii]] mat[[ii,jj]] aux[n,jj,mv-UnitVector[3,ii]]],{ii,3},{jj,5}]]])/n];
cr=CoefficientRules[raw,{z,a1,a2,a3}];
arcSum=Expand[Total[(Last[#] arc[First[First[#]]-16,Rest[First[#]]])&/@cr]];
log["nonzero arc terms; grouped input",Length[arcSum],Length[cr]];
ok["arc terms are monomials",AllTrue[List@@arcSum,FreeQ[#,Plus]&]];
ok["endpoint cancellation",FreeQ[arcSum,bt]];
(* Differentiation of moving poles. g[{}] denotes 1, retained as a basis element. *)
abc={0,1,-1,I,-I};
res[q_]:=res[q]=Module[{rr=Cancel[q],cf},
 cf=Table[Cancel[(y-u) rr]/.y->u,{u,abc}];
 If[!zero[rr-cf.(1/(y-abc))],log["unresolved pole",rr];Quit[4]];cf];
terms[expr_]:=If[Head[expr]===Plus,List@@expr,{expr}];
prefx[expr_,u_]:=expr/.g[w_]:>g[Prepend[w,u]];
low[0]=g[{}];
low[n_]:=low[n]=Sum[Binomial[n,j] (2 p)^(n-j) j! Total[Map[Function[w,Times@@(If[#===I,-2,2]&/@w) g[w]],Tuples[{I,-I},j]]],{j,0,n}];
ini[j_,mv_]:=If[j<=3,end[mv,True] p/(1+mv[[1]]+mv[[3]]),0];
fj[j_,mv_]:=fj[j,mv]=Module[{aj=alpha[[j]],vec,lo,sub,delta,co},
 lo=If[mv[[1]]+mv[[3]]==0,low[mv[[2]]],0];
 vec=res[-D[aj,y]/(1-aj)] end[mv,True] g[{}]-res[-D[aj,y]/(-I-aj)] lo;
 Do[If[mv[[ii]]>0,sub=mv-UnitVector[3,ii];
 vec+=mv[[ii]] res[vert[[ii]]] fj[j,sub];
 Do[co=mv[[ii]] mat[[ii,ll]];
 If[co!=0&&ll!=j,delta=aj-alpha[[ll]];
 vec+=co res[D[delta,y]/delta] (fj[j,sub]-fj[ll,sub])],{ll,5}]],{ii,3}];
 vec=Expand/@vec;
 If[(vec[[1]]/.g[w_]:>Boole[w==={}])=!=0,log["log at zero",j,mv];Quit[5]];
 Expand[ini[j,mv] g[{}]+Total[MapThread[prefx,{vec,abc}]]]];
(* keep empty word coefficients when no ff occurs *)
arcWords=Expand[Total[Map[If[FreeQ[#,ff],# g[{}],#/.ff->fj]&,terms[arcSum]]]];
wlist=DeleteDuplicates[Cases[arcWords,g[w_]:>w,Infinity]];
log["parameter terms and words",Length[arcWords],Length[wlist],MinMax[Exponent[#,y]&/@terms[arcWords]]];
log["p-word pairs",Length[DeleteDuplicates[(#/.y->1)&/@(Map[Function[te,{Exponent[te,p],Cases[te,g[_],{0,Infinity}]}],terms[arcWords]])]]];
ok["analytic lower words",AllTrue[wlist,(#==={}||Last[#]=!=0)&]];
ok["polynomial after y^9",PolynomialQ[Expand[y^9 arcWords],y]];
log["ARC DONE"];
(* Independent first primitive certificate. Reconstruct d_z of the boundary part and all residual kernels. *)
theta={a1,a2,a3};
angmon[mi_]:=Times@@MapThread[pow,{theta,mi}];
pz[0,mi_]:=0;
pz[n_,mi_]:=pz[n,mi]=Expand[(z^n angmon[mi]-Total[Flatten[Table[
 If[mi[[ii]] mat[[ii,jj]]==0,0,With[{ml=mi-UnitVector[3,ii]},mi[[ii]] mat[[ii,jj]]
 If[jj==1,pz[n,ml],Sign[n] Total[Table[alpha[[jj]]^(n-dd) pz[dd,ml],{dd,Min[0,n]+1,Max[0,n]}]]]]],
 {ii,3},{jj,5}]]])/n];
aprim=Expand[Total[(Last[#] pz[First[First[#]]-16,Rest[First[#]]])&/@cr]];
bd=Expand[(aprim/.{z->1,a1->2p,a2->2p,a3->p})-(aprim/.{z->-I,a1->0,a2->bt,a3->0})];
ok["first primitive boundary",Expand[bd-(arcSum/.ff[_,_]->0)]===0];
zzden=Times@@(z-alpha);
zk=Table[Expand[Times@@Delete[z-alpha,j]],{j,5}];
arKernel=arcSum-bd;
rem=Expand[arKernel/.ff[j_,mi_]:>zk[[j]] angmon[mi]];
dprim=Expand[zzden D[aprim,z]+(D[aprim,#]&/@theta).mat.zk+rem-zzden raw/z^17];
ok["first primitive derivative after clearing poles",dprim===0];
log["ARC PRIMITIVE DONE"];
(* Exact decomposition by finite-dimensional coefficient map *)
base=y^9 den^17;
basis=Join[Table[{0,j},{j,-9,7}],Flatten[Table[{u,j},{u,{I,-I}},{j,-17,-1}],1]];
col[f_]:=PadRight[CoefficientList[Expand[f],y],51];
trans=Transpose[(col[Cancel[base (y-First[#])^Last[#]]]&/@basis)];
inv=Inverse[trans];
ok["partial fractions exact inverse",inv.trans===IdentityMatrix[51]];
(* endpoint at 1, logarithmic regularization *)
reg[{}]=word[{}];
reg[w_List]:=reg[w]=If[First[w]=!=1,word[w],Module[{r=Rest[w],k=Length[First[Split[w]]]},
 -Total[Table[reg[Insert[r,1,j]],{j,k+1,Length[w]}]]/k]];
tay[{},n_]:=Boole[n===0];
tay[w_,0]:=0;
tay[w_,n_]:=tay[w,n]=If[First[w]===0,tay[Rest[w],n]/n,
 -Total[Table[First[w]^(j-n) tay[Rest[w],j],{j,0,n-1}]]/n];
(* primitive (y-u)^d divided by (y-a), partial fractions *)
recurse[u_,d_,a_,w_]:=If[a===u,integ[u,d-1,w],
 (a-u)^d integ[a,-1,w]+Sign[d] Total[Table[(a-u)^(d-1-j) integ[u,j,w],{j,Min[0,d],Max[0,d]-1}]]];
integ[u_,-1,w_]:=If[u===0&&w==={},0,reg[Prepend[w,u]]];
integ[u_,j_,w_]:=integ[u,j,w]=Module[{d=j+1,hi,lo},
 hi=(1-u)^d reg[w];
 lo=If[u===0,If[d<0,tay[w,-d],0],(-u)^d tay[w,0]] word[{}];
 Expand[(hi-lo-If[w==={},0,recurse[u,d,First[w],Rest[w]]])/d]];
ok["Taylor and shuffle checks",zero[{tay[{0,I},2]-1/4,reg[{1,1,-1}]-word[{-1,1,1}],integ[0,-2,{-1}]-word[{}]+2 word[{-1}]}]];
grouped=CoefficientRules[Expand[y^9 arcWords],g/@wlist];
oneInt[row_]:=Module[{ww=wlist[[First[FirstPosition[First[row],1]]]],v},
 v=inv.col[Last[row]];
 Total[Table[If[v[[j]]===0,0,v[[j]] integ[basis[[j,1]],basis[[j,2]],ww]],{j,Length[basis]}]]];
kfull=Expand[Total[oneInt/@grouped]];
log["raw K terms",Length[kfull],kfull];
(* build multilinear words without any input table *)
lx={{0,1}};ly={{-1,1},{1,-1}};ld={{I,1},{-I,1}};
lu=Join[ld,{{0,-1}}];lv={{-1,1},{1,1},{0,-1}};lz={{I,I},{-I,-I}};
cat[letters__]:=Total[Map[Function[tup,Times@@tup[[All,2]] word[tup[[All,1]]]],Tuples[{letters}]]];
ca=16/231;cb=77/3072;cc0=487673/1025024;
short=p^4(-253973 word[{}]/4612608-8415 cat[lz]/65536)+
 p^2(4208788 cat[lz]/9018009+cc0 cat[lx,ly]-cb cat[lx,ld]+ca cat[ld,ly])-
 5169805 cat[lx,ly]/1731457728+4171738 cat[lx,lu,ly]/9018009-
 ca (cat[lu,lv,lx,ly]+cat[lu,lx,lu,ly])+(cc0+ca) cat[lx,lv,lu,ly]+cb (cat[lx,lu,lu,ly]-cat[lx,lx,lx,ly]);
deltaK=Expand[kfull-short];
log["eq5 residual",deltaK];
ok["eq5, all words",deltaK===0];
log["SECOND DONE"];
(* Forensic count of monomials before summing over z and angle powers. *)
monid[t_]:=t/(t/.{ff[_,_]->1,p->1,y->1,bt->1});
pieces=(Expand[Last[#] arc[First[First[#]]-16,Rest[First[#]]]])&/@cr;
before=DeleteDuplicates[monid/@DeleteCases[Flatten[terms/@pieces],0]];
log["support before combining z, angles and p",Length[before],Count[before,t0_/;!FreeQ[t0,bt]]];
log["keys absent in final sum",Length[Complement[before,monid/@terms[arcSum]]]];
(* New integration by constructing a full symbolic primitive in the differential algebra.
   All coefficient functions use common denominator base. At each step subtract d(P_w G_w). *)
allw=Union[Flatten[Table[Drop[w,j],{w,wlist},{j,0,Length[w]}],1]];
Do[num[w]=0;pr[w]=0,{w,allw}];
Do[num[wlist[[First[FirstPosition[First[line],1]]]]]=Last[line],{line,grouped}];
const=0;bottom=0;negative=0;diff=0;hiSum=0;principal=0;
Do[
  nm=Together[num[w]]; 
  edge=Table[Together[(y-u) nm/base]/.y->u,{u,{-1,1}}];
  nm=Together[nm-base edge.{1/(y+1),1/(y-1)}];
  If[!PolynomialQ[nm,y]||Exponent[nm,y]>50,log["outside basis",w,Factor[Denominator[Together[nm]]],Exponent[Numerator[Together[nm]],y],edge];Quit[7]];
  vv=inv.col[nm];
  poles0=Table[Total[MapThread[If[#1==={u,-1},#2,0]&,{basis,vv}]],{u,{0,I,-I}}];
  poles=Join[poles0,edge];letters={0,I,-I,-1,1};
  principal=Total[MapThread[If[Last[#1]==-1,0,#2 (y-First[#1])^(1+Last[#1])/(1+Last[#1])]&,{basis,vv}]];
  (* reconstruct derivative as a separate formal expression *)
  diff+= (D[principal,y]+poles.(1/(y-letters))) g[w];
  If[w =!= {},num[Rest[w]]-=base principal/(y-First[w]);diff+=principal g[Rest[w]]/(y-First[w])];
  hiSum+=(principal/.y->1) reg[w]+Total[MapThread[If[w==={}&&#1==0,0,#2 reg[Prepend[w,#1]]]&,{letters,poles}]];
  If[w==={},log["log y lower coefficient",Expand[First[poles]]];ok["no lower log",zero[First[poles]]]];
  Do[With[{u=basis[[ii,1]],rj=basis[[ii,2]]+1,co=vv[[ii]]},
    If[rj!=0&&co=!=0,Which[
      u===0&&rj<0,bottom+=co/rj tay[w,-rj];negative+=co/rj Total[Table[tay[w,j] y^(rj+j),{j,0,-rj-1}]],
      u=!=0&&w==={},const+=co/rj (-u)^rj]]],{ii,51}],
  {w,Reverse[SortBy[allw,Length]]}];
log["lower regular, lower principal times Taylor, F shift if all principal corrections omitted",Expand[const],Expand[bottom],Expand[pref (bottom/.p->I Pi/2)]];
ok["finite correction",zero[bottom-p^2/2160]];log["negative Laurent",Expand[negative]];ok["lower principal parts cancel",zero[negative]];
ok["second primitive endpoint evaluation",zero[Expand[hiSum-(bottom+const) word[{}]-kfull]]];
residual=Expand[diff-arcWords/den^17];
rrules=CoefficientRules[residual,g/@allw];
ok["all coefficients of primitive derivative",AllTrue[Last/@rrules,zero]];
log["PRIMITIVE DONE"];
(* Independent quotient-space calculation. Work with literal letters, not codes. *)
valid[n_]:=valid[n]=Select[Tuples[abc,n],First[#]=!=1&&Last[#]=!=0&];
canon[w_]:=First[Sort[{w,Conjugate[w]}]];
real[expr_]:=Expand[expr/.word[w_]:>cw[canon[w]]];
sh[{},b_]:={b}; sh[a_,{}]:={a}; sh[{},{}]:={{}};
sh[a_,b_]:=Join[Prepend[#,First[a]]&/@sh[Rest[a],b],Prepend[#,First[b]]&/@sh[a,Rest[b]]];
sha[a_,b_]:=Total[word/@sh[a,b]];
tform[-1]={{-1,-1}};
tform[x_]:={{(1-x)/(1+x),1},{-1,-1}};
quad[0]={{0,2}};quad[1]={{1,1},{-1,1}};quad[-1]={{I,1},{-I,1}};
(* convert letters to gaps and adjacent colors. sign is (-1)^(depth lost) *)
encode[w_]:=Module[{ix=Flatten[Position[w,Except[0],{1},Heads->False]],vals},
 vals=w[[ix]];Transpose[{Differences[Prepend[ix,0]],Most[Prepend[vals,1]]/vals}]];
decode[seq_]:=Flatten[MapThread[Append[ConstantArray[0,#1-1],#2]&,{seq[[All,1]],Rest[FoldList[Divide,1,seq[[All,2]]]]}]];
mix[{},b_]:={b};mix[a_,{}]:={a};mix[{},{}]:={{}};
mix[a_,b_]:=Join[Prepend[#,First[a]]&/@mix[Rest[a],b],Prepend[#,First[b]]&/@mix[a,Rest[b]],
 Prepend[#,{a[[1,1]]+b[[1,1]],a[[1,2]] b[[1,2]]}]&/@mix[Rest[a],Rest[b]]];
stuf[a_,b_]:=Module[{v=encode[a],w=encode[b]},
 Total[(-1)^(Length[v]+Length[w]-Length[#]) word[decode[#]]&/@mix[v,w]]];
mkrows[n_]:=Join[
 Map[(word[#]-(-1)^n (cat@@(tform/@Reverse[#])))&,valid[n]],
 Map[(word[#]-(cat@@(quad/@#)))&,Select[valid[n],FreeQ[#,I|-I]&]],
 Flatten[Table[sha[v,w]-stuf[v,w],{j,1,Floor[n/2]},{v,valid[j]},{w,valid[n-j]}]]];
shsum[expr_,b_]:=Expand[expr/.word[a_]:>sha[a,b]];
refs[2]={cat[lx,ly]};
refs[3]={shsum[cat[lx,ly],{-1}]};
refs[4]={cat[lx,lx,lx,ly],shsum[cat[lx,ly],{-1,-1}]};
targets[2]={cat[ld,ly],cat[lx,ld]};
targets[3]={cat[lx,lu,ly]};
targets[4]={cat[lx,lv,lu,ly],cat[lu,lv,lx,ly]+cat[lu,lx,lu,ly],cat[lx,lu,lu,ly]};
vals[2]={Pi^2/4};vals[3]={Pi^2 Log[2]/4};vals[4]={Pi^4/48,Pi^2 Log[2]^2/8};
pk[n_]:=kfull/.word[w_]:>If[Length[w]===n,word[w],0];
ok["weight support",zero[Sum[pk[j],{j,0,4}]-kfull]];
ok["real conjugate pairs",And@@Table[Expand[(pk[j]/.word[w_]:>word[Conjugate[w]])-pk[j]]===0&&FreeQ[terms[pk[j]]/.word[_]->1,_Complex],{j,2,4}]];
rawK=(pk[0]/.word[{}]->1)+(pk[1]/.{word[{I}]->zz/(2 I),word[{-I}]->-zz/(2 I)}/.zz->-Pi/2);
ok["weight 1 integral",zero[Integrate[I (1/(x-I)-1/(x+I)),{x,0,1}]+Pi/2]&&zero[pk[1]-(4208788 p^2/9018009-8415 p^4/65536)cat[lz]]];
ok["odd sums",zero[Table[2 (1-2^(-j)) Zeta[j]-First[vals[j]],{j,{2,4}}]]];
Do[
 ok[{"colors roundtrip",n},And@@(decode[encode[#]]===#&/@valid[n])];
 columns=cw/@DeleteDuplicates[canon/@valid[n]];
 rows=DeleteDuplicates[DeleteCases[real/@mkrows[n],0]];
 matR=Normal[CoefficientArrays[rows,columns][[2]]];
 ok[{"legality",n},MatrixQ[matR,IntegerQ]&&Expand[matR.columns-rows]===ConstantArray[0,Length[rows]]];
 ns=NullSpace[matR];log["n, dimensions, rank, nullity",n,Dimensions[matR],Length[columns]-Length[ns],Length[ns]];
 proj[expr_]:=ns.Table[Coefficient[real[expr],v],{v,columns}];
 refm=Transpose[proj/@refs[n]];
 index=Flatten[FirstPosition[#,Except[0],Missing[],{1},Heads->False]&/@RowReduce[Transpose[refm]]];
 ok[{"references",n},Length[index]==Length[refs[n]]&&MatrixRank[refm]==Length[refs[n]]];
 coordinates[expr_]:=Module[{bvec=proj[expr],sol},
 sol=LinearSolve[refm[[index]],bvec[[index]]];
 If[!zero[refm.sol-bvec],log["unresolved",n,expr];Quit[6]];sol];
 coeffs[n]=coordinates/@targets[n];
 contribution=coordinates[pk[n]];
 log["n, derived (6), K projection",n,coeffs[n],contribution];
 rawK+=contribution.vals[n],
 {n,2,4}];
ok["eq6",Table[coeffs[n],{n,2,4}]==={{{1/2},{1/6}},{{-1}},{{1,1},{3/2,-1},{1/2,1}}}];
kexact=Expand[rawK/.p->I Pi/2];
fexact=Expand[fCap+pref kexact];
log["K from raw terms",kexact];log["F from K",fexact];
log["independent decimal after elimination",N[fexact,70]];
ok["eq1",zero[fexact-(9469773/16032016-678 Pi/5005+(810 Log[2]^2/1001-18772821 Log[2]/16032016-15509415/2052098048)/Pi)]];
gen=Pi^(3/2)/4 Gamma[(1+lam)/2]/Gamma[1+lam/2];
ok["independent beta coefficients",TrueQ[FullSimplify[Table[(D[gen,{lam,j}]/.lam->0)/j!,{j,0,2}]=={Pi^2/4,-Pi^2 Log[2]/4,Pi^4/96+Pi^2 Log[2]^2/8}]]];
log["RELATIONS DONE"];
log["DONE"]; Quit[0];
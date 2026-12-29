"""Exact 1D angular tail certificate. Python 3.10+, standard library only.
Proof operations use int, Fraction and math.isqrt. CLI and execution in README.
"""
from math import isqrt, factorial
from fractions import Fraction as R
from bisect import bisect_right
from itertools import product
import sys
if not __debug__:
    raise RuntimeError("assertions required")
P=112
Q=1<<P
Q2=Q*Q
X=8*Q
CUT=Q>>48
PI=3141592653589793
TEN=10**15
FEES=(2114,10054,14661,15261)
SLOPES=(5000,11000,11000,9330)
def constants():
    # Machin identity with alternating bounds
    def atan(n,k):
        return sum(R((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(k))
    assert R(PI,TEN)<16*atan(5,16)-4*atan(239,17)
    assert 16*atan(5,17)-4*atan(239,16)<R(PI+1,TEN)
    m=b=last=0
    for dm,db in zip(SLOPES,FEES):
        m+=R(dm,100000); b+=R(db,100000)
        assert m<1-R(2*TEN,PI) and R(db,dm)>last
        last=R(db,dm)
        l,h=R(0),R(1)
        for _ in range(40):
            mid=(l+h)/2
            c=sum((-1)**i*mid**(2*i)/factorial(2*i) for i in range(12))
            if c>1-m:l=mid
            else:
                assert c+mid**24/factorial(24)<1-m
                h=mid
        t=2*m-m*m
        assert 0<l<1 and (b/2+(1-m)*l)**2>t

# tabulation by upper arithmetic and lower geometric AGM sequences
def elliptic(x,neg):
    # x in units Q. Auxiliary scale T guarantees a positive lower AGM.
    T=1<<180
    a=x<<(180-P)
    y=isqrt((T-a if neg else T+a)*T)
    Y=y+1
    if neg:
        lo=(T+y)**3*(3*T-y)
        hi=(T+min(T,Y))**3*(3*T-min(T,Y))
        z=isqrt(max(0,T-Y)**3*(3*T+Y)*T*T//hi)
        Z=isqrt((T-y)**3*(3*T+y)*T*T//lo)+1
        c=isqrt(lo); C=isqrt(hi)+1
        num=8*x*T*T*T
    else:
        z=isqrt((y-T)**3*(3*T+y)//(16*y*T))
        Z=isqrt((Y-T)**3*(3*T+Y)//(16*Y*T))+1
        c=isqrt(y*T); C=isqrt(Y*T)+1
        num=2*x*T*T
    assert z and c
    l,h=T,T
    for _ in range(13):
        l,z=(l+z)//2,isqrt(l*z)
        h,Z=(h+Z+1)//2,isqrt(h*Z)+1
    low=num*PI//(C*h*TEN)
    high=num*(PI+1)//(c*z*TEN)+1
    assert 0<low<=high
    return low,high

# variable-resolution dyadic mesh. Exact clamp below the first abscissa.
def build_fg(neg):
    A=[0]; B=[0]
    lut=[None]*(P+6)
    for j in range(-84,0 if neg else 3):
        n=12 if j>=-10 else 8 if j>=-50 else 5
        shift=P+j-n
        lut[P+j+1]=(shift,len(A)-(1<<n))
        for i in range(1<<n,2<<n):
            a,b=elliptic(i<<shift,neg)
            A.append(a); B.append(b)
    a,b=elliptic(Q if neg else X,neg)
    A.append(a); B.append(b)
    return A,B,lut
def idx(y,lut):
    if y<Q>>84:return 0
    v,w=lut[y.bit_length()]
    return (y>>v)+w
def lower(y,tbl):
    if y>=(Q if tbl is G else X):return tbl[0][-1]
    assert y>=0
    return tbl[0][idx(y,tbl[2])]
def upper(y,tbl):
    if y>=(Q if tbl is G else X):return tbl[1][-1]
    assert y>=0
    return tbl[1][idx(y,tbl[2])+1]

# Free choice of positive weight. Values below define it exactly.
nodes=[49152,48759,51773,54067,54938,56107,57043,57844,58519,59079,59550,59952,60298,60600,60866,61103,61316,61509,61685,61847,61996,62135,62264,62386,62500,62609,62712,62811,62905,62996,63084,63168,63251,63330,63408,63485,63559,63632,63702,63767,63831,63893,63955,64016,64076,64136,64195,64253,64311,64368,64425,64482,64538,64594,64649,64704,64759,64813,64867,64921,64974,65027,65079,65131,65182,65232,65282,65331,65380,65427,65470,65512,65553,65592,65631,65669,65705,65740,65774,65807,65839,65870,65901,65931,65962,65992,66022,66053,66085,66118,66152,66188,66225,66265,66307,66351,66399,66449,66501,66555,66609,66666,66726,66788,66854,66922,66994,67068,67144,67223,67304,67387,67472,67558,67645,67733,67822,67910,67999,68088,68176,68265,68353,68441,68526,68606,68677,68743,68805,68863,68918,68969,69016,69058,69096,69131,69162,69190,69215,69236,69253,69267,69276,69282,69285,69284,69280,69271,69256,69231,69196,69148,69081,68992,68879,68758,68638,68522,68413,68317,68239,68181,68139,68099,68055,68000,67935,67864,67796,67736,67690,67658,67639,67628,67620,67614,67608,67602,67595,67585,67573,67557,67540,67524,67511,67499,67489,67480,67471,67463,67455,67447,67439,67431,67422,67413,67404,67394,67382,67370,67357,67345,67333,67321,67310,67300,67290,67280,67271,67262,67253,67244,67236,67228,67220,67212,67205,67197,67190,67181,67169,67156,67144,67131,67120,67109,67099,67089,67079,67070,67062,67054,67046,67040,67034,67029,67025,67022,67019,67017,67015,67014,67013,67013,67014,67014,67015,67015,67011,67001,66987,66970,66950,67174,68157,69140,69337,69095,69092,69104,69127,69154,69182,69213,69246,69281,69318,69358,69399,69443,69489,69537,69587,69639,69693,69749,69807,69866,69928,69990,70055,70121,70188,70256,70321,70382,70442,70504,70566,70629,70692,70756,70814,70857,70892,70923,70952,70980,71006,71032,71055,71077,71097,71113,71123,71129,71132,71132,71128,71121,71111,71096,71077,71049,71007,70939,70859,70772,70678,70578,70472,70359,70240,70115,69987,69856,69726,69599,69478,69366,69265,69170,69043,68856,68656,68465,68288,68130,67993,67884,67814,67826,67990,68255,68545,68838,69090,69192,69150,69091,69069,69158,69498,70020,70574,71111,71574,71947,72433,72648,72557,72385,72205,72018,71829,71637,71442,71243,71040,70833,70619,70390,70148,69898,69643,69383,69118,68848,68575,68293,67995,67688,67379,67068,66758,66451,66143,65844,65560,65293,65046,64819,64613,64429,64267,64126,64003,63893,63804,63738,63695,63673,63672,63689,63724,63774,63837,63912,63997,64089,64186,64287,64389,64491,64592,64689,64783,64871,64954,65030,65099,65160,65213,65257,65293,65321,65341,65352,65355,65350,65338,65318,65291,65258,65218,65172,65120,65062,64999,64931,64859,64782,64700,64615,64525,64432,64332,64222,64108,63991,63870,63748,63622,63494,63363,63230,63095,62957,62816,62673,62527,62379,62228,62074,61917,61756,61593,61426,61256,61081,60903,60720,60533,60340,60142,59938,59728,59511,59288,59058,58820,58574,58319,58054,57779,57492,57193,56880,56552,56208,55845,55463,55057,54627,54165,53670,53138,52566,51947,51273,50537,49726,48827,48300,47251,46006,44564,44564,44564,44564,44564,44564,44564]
def tune():
    w=nodes.copy()
    for i,d in enumerate([0,30,65,110,180,250,300,300,300,300,225,180,120,70,40]):
        w[247+i]+=d
    for i in range(513):
        w[i]+=max(0,500-22*abs(i-350))+max(0,300-22*abs(i-502))+max(0,220-30*abs(i-4))
    return w
def wvalue(t,w):
    v=X-t
    p,r=divmod(t*64,Q)
    a=(w[p]*(Q-r)+w[p+1]*r)//65536
    v1=(43*Q//100-3*t//400+3*isqrt(t*v)//20)*isqrt(t*Q)//Q
    v2=(Q+2*((t**10*Q)//X**10))*isqrt(X*Q2//v)//(25*Q)
    bump1=Q* (66*Q)**4//(4*((66*Q)**4+(100*t-580*Q)**4))
    bump2=Q* (3*Q)**4//(25*((3*Q)**4+(4*t-8*Q)**4))
    return a*(v1+v2)*(Q+bump1+bump2)//Q2
NW=11
HALF=50<<NW
def widx(t):
    y=min(t,X-t)
    if y<CUT:return 0 if t<4*Q else 2*HALF+1
    j=y.bit_length()-1
    i=((j-P+48)<<NW)+(y>>(j-NW))-(1<<NW)
    if y==4*Q:return HALF
    return 1+i if t<4*Q else 2*HALF-i
def build_w():
    w=tune()
    a=[3*Q//100]
    # piecewise constant w = sqrt(t) g(t)
    for j in range(-48,2):
        step=(Q<<2)>>(2-j+NW)
        for i in range(1<<NW,2<<NW):
            x=i*step
            a.append(wvalue(x+step//2,w))
    for j in range(1,-49,-1):
        step=(Q<<2)>>(2-j+NW)
        for i in range((2<<NW)-1,(1<<NW)-1,-1):
            x=i*step
            a.append(wvalue(X-x-step//2,w))
    assert len(a)==2*HALF+1
    assert widx(CUT)==1 and widx(X-CUT)==2*HALF
    assert min(a)>0
    # check all bins in three analytic endpoint estimates
    d=Q>>20
    assert min(a[:widx(d)+1])*1000>=29*Q and max(a[:widx(d)+1])*1000<=31*Q
    for j in range(-48,-20):
        step=(Q<<2)>>(2-j+NW)
        for i in range(1<<NW,2<<NW):
            v=i*step; V=v+step
            val=a[widx(X-v)]
            assert val**2*V*1000**2<=84**2*Q2*(X-V)
            assert val**2*v*1000**2>=79**2*Q2*(X-v)
    # Middle g <= 200. Test via lower t endpoint in each bin.
    for j in range(-20,2):
        step=(Q<<2)>>(2-j+NW)
        for i in range(1<<NW,2<<NW):
            for t in [i*step,X-(i+1)*step]:
                assert a[widx(t+step//2)]**2<=200**2*t*Q
    return a
def wrange(t,T):
    i,j=widx(t),widx(T)
    if i==j:return W[i],W[i]
    a=W[i:j+1]
    return min(a),max(a)

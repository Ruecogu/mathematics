from fractions import Fraction as Q
from math import factorial as f, comb, lcm
from functools import cache
@cache
def scale(k):
    # 3x3 Gaussian determinant moments and divide out Beta(1,3)
    return Q(f(2*k+1)*f(2*k)*comb(2*k+3,3),2**(4*k)*f(k))

@cache
def anchor(k):
    # radial integral 4 B(2n+1,2k-2n+4)/(5/2)_{k-n}/n!
    a=[f(2*n)//f(n)*4**(k-n)*f(k-n+1) for n in range(k+1)]
    b=[sum(a[i]*a[j-i] for i in range(j+1)) for j in range(k+1)]
    return scale(k)*f(k)*Q(24,f(2*k+4))**4*sum(b[i]*b[k-i] for i in range(k+1))

@cache
def free(k):
    rf=[Q(1)]
    for i in range(k):rf.append(rf[-1]*Q(5+2*i,2))
    # A=sum u_i r_i^2, B=sum u_i r_i, C=sum u_i (u_i are formal variables)
    P={}
    for a in range(k+1):
        for b in range(k+1-a):
            for c in range(k+1-a-b):
                n=a+b+c
                P[a,b,c]=Q(4,(2*k+4-b-2*c)*f(a)*f(b)*f(c))/rf[k-n]
    den=lcm(*(v.denominator for v in P.values()))
    P=[(a,b,c,int(v*den)) for (a,b,c),v in P.items()]
    R={(0,0,0):1}
    for j in range(5):
        T={}
        for (x,y,z),v in R.items():
            for a,b,c,w in P:
                i,h,l=x+a,y+b,z+c
                if i>k or l>k or max(i,l)*2+h>2*k:continue
                if j==4 and (i!=l or 2*i+h!=2*k):continue
                key=i,h,l
                T[key]=T.get(key,0)+v*w
        R=T
    t=sum((-1)**(k-i)*comb(k,i)*f(i)**2*f(2*k-2*i)*R[i,2*(k-i),i] for i in range(k+1))
    return scale(k)*Q(t,den**5)

if __name__=='__main__':
    for k in range(13):print(k,float(anchor(k)),float(free(k)),flush=True)
    assert anchor(0)==free(0)==1
    print('anchor 260',float(anchor(260)))
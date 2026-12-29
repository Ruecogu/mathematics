import math,struct
S=1<<208
X=1<<54
def ceilroot(x):
    return math.isqrt(x-1)+1 if x else 0
def node(z,neg):
    if z==0:return (0,0)
    x=z*(S//X)
    v=S*(S-x if neg else S+x)
    l=math.isqrt(v); h=ceilroot(v)
    if neg:
        a=math.isqrt(((S+l)**3*(3*S-h))//(S*S))
        A=ceilroot(-(-((S+h)**3*(3*S-l))//(S*S)))
        b=math.isqrt(((S-h)**3*(3*S+l))//(S*S))
        B=ceilroot(-(-((S-l)**3*(3*S+h))//(S*S)))
        num=16*x
    else:
        a=math.isqrt(S*l); A=ceilroot(S*h)
        b=math.isqrt(((l-S)**3*(3*S+l))//(16*S*S))
        B=ceilroot(-(-((h-S)**3*(3*S+h))//(16*S*S)))
        num=4*x
    for _ in range(13):
        a,b=(a+b)//2,math.isqrt(a*b)
        A,B=(A+B+1)//2,ceilroot(A*B)
    return num*X//max(A,B),-(-num*X//min(a,b))
def data():
    keys=[0]
    for j in range(57):
        n=min(1<<j,8192 if j>=47 else (1024 if j>=38 else 128))
        keys.extend(range(1<<j,2<<j,(1<<j)//n))
    keys.append(8*X)
    return b''.join(struct.pack('<5Q',z,*node(z,False),*node(min(X,z),True)) for z in keys)

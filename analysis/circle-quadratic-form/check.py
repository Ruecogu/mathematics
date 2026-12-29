"""Transcript consistency and rational comparisons only."""
from fractions import Fraction as Q
from pathlib import Path
import json,sys
if not __debug__: raise RuntimeError('enable assertions')
def low(group,lines):
    trial=group=='trial'
    ds=(4,6,10) if trial else (0,2,8,12,14)
    m=6144 if trial else 4160
    it=iter(lines)
    for a in range(0,m//2,256): assert next(it)==f'sweep {group} {a}'
    pairs=sum(m-i for i in range(32,m-32))
    assert next(it)==f'rows {m-64} ordered pairs {pairs}'
    values={}
    for d in ds:
        row=next(it).split()
        assert len(row)==9 and row[:5]==['D',str(d),'negative',str(int(trial or d==0)),'minpivot']
        assert int(row[5])>0 and row[6:8]==['max','E/B'] and 0<=Q(row[8])<Q(768,1000)
        values[d]={'negative':int(row[3]),'minpivot':int(row[5])}
        if trial:
            row=next(it).split()
            assert row[:2]==['J','numerator'] and row[3:5]==['norm','numerator'] and row[6]=='slack' and len(row)==8
            j,n=int(row[2]),int(row[5])
            frac=Q(11*n,64<<48)
            delta=-Q(j,1<<60)-Q(1,10**8)
            assert n>0 and delta>Q(17,10000)>Q(46*11,64*5000)
            assert delta-Q({4:1,6:7,10:19}[d],1000)*frac==Q(row[7])>0
            limit=1-delta/frac
            ppm=(limit*10**6)//1+1
            assert ppm=={4:998870,6:992754,10:980072}[d]
            values[d].update(j=j,n=n,limit=str(limit),ppm=ppm)
    for d in ds:
        row=next(it).split()
        v=values[d]
        assert len(row)==6 and row[:5]==['reverse',str(d),'negative',str(v['negative']),'minpivot'] and int(row[5])>0
        if trial:
            assert next(it)==f"J {v['j']} norm {v['n']} lambda <= {v['limit']} strict ppm {v['ppm']}"
        assert next(it)==f'PASS {d}'
    assert list(it)==['crosscheck PASS '+group]
    return values
def middle(lines):
    assert "COMPLETE"==lines[-1] and "AGM 180523b08ed0757870a10c4ce5ee6f823e315363dc1bc953ccb8c184253caf3a" in lines
    modes=[]; bounds=[]
    for line in lines:
        assert not line.startswith('FAIL')
        if not line.startswith('PASS '): continue
        d,n,m,diag,ratio,gap,pivot,err=map(int,line.split()[1:])
        assert (n,m)==((346,3200) if d<=126 else (650,4160) if d<=318 else (1274,6336))
        assert min(diag,ratio,gap,pivot,err)>0
        r=max(Q(82,100),Q(ratio,10**6))
        mu=Q(1,1024)-Q((n-2)*err,2**44)
        assert r<=Q(869,1000) and mu>=Q(36,100000)
        cap=Q(999,1000)-mu*(Q(999,1000)-r)
        assert cap<=Q(9989532,10**7)<Q(4999,5000)
        modes.append(d)
        bounds.append((cap,d))
    assert modes==list(range(16,384,2))
    return [(str(x),d) for x,d in (max(bounds[:72]),max(bounds[72:]))]
def tail(lines):
    groups=[(-48,-9,16,20),(-9,-3,96,96),(-3,0,736,736),(0,2,928,928)]
    want=set()
    for i,(a,b,n,m) in enumerate(groups):
        for side in range(2):
            want.update((i,side,j,j+16) for j in range(0,(b-a)*n,16))
    counts=[[0,0,10**50] for _ in groups]
    summaries={}
    assert lines[-1]=='proof160.py 0'
    for l in lines[:-1]:
        kind,*rest=l.split()
        if kind=='PASS':
            degree,i,*result=map(int,rest)
            assert degree==160 and i not in summaries
            summaries[i]=result
            continue
        assert kind=='OK'
        i,side,j,end,degree,*rest=map(int,rest)
        want.remove((i,side,j,end))
        a,b,n,m=groups[i]
        hist=rest[:5]
        boxes,indicator,t,T=rest[5:]
        assert min(hist)>=0 and sum(c*(16>>u) for u,c in enumerate(hist))==16*(end-j)
        def cells(r): return 2*(1+sum(max(12,r>>max(0,-u-5)) for u in range(-30,-1)))
        assert boxes==sum(c*cells(m<<u) for u,c in enumerate(hist))
        assert degree==160 and indicator>0
        def edge(h):
            octave,r=divmod(h,n)
            return ((1<<(112+a+octave))*(n+r))//n
        if side:t,T=(8<<112)-T,(8<<112)-t
        assert edge(j)<=t<T<=edge(end)
        c=counts[i];c[0]+=sum(hist);c[1]+=boxes;c[2]=min(c[2],indicator)
    assert not want and summaries==dict(enumerate(counts))
    assert counts==[[1248,950976,170677643],[2455,11338382,16597],[4416,34427136,480199],[3873,40579516,1592]]
    return counts

def check(root):
    def lines(name):return (root/(name+'.log')).read_text(encoding='utf-8').splitlines()
    l=lines('rank');t=lines('trial')
    a=low('rank',l)|low('trial',t)
    assert sorted(a)==list(range(0,16,2))
    m=lines('middle-replay');h=lines('tail')
    b=middle(m);c=tail(h)
    def rejects(fn,*args):
        try: fn(*args)
        except (AssertionError,ValueError,KeyError,IndexError):return
        raise AssertionError('mutation passed')
    rejects(low,'rank',[x.replace('D 0 negative 1','D 0 negative 0') for x in l])
    rejects(low,'trial',[x for x in t if not x.startswith('J numerator')])
    rejects(low,'trial',[x.replace('strict ppm 998870','strict ppm 998869') for x in t])
    rejects(low,'rank',[x for x in l if x!='PASS 14'])
    rejects(middle,[x for x in m if not x.startswith('PASS 158 ')])
    rejects(middle,[x for x in m if not x.startswith('PASS 382 ')])
    rejects(tail,h[1:])
    rejects(tail,[h[0]]+h)
    return dict(status='Transcript checks only',low=a,middle_maxima=b,tail=c,
        conditional_coefficient=str((1-Q(4999,5000))/31),rejected_mutations=8)
if __name__=='__main__':
    root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'reference'
    print(json.dumps(check(root),indent=2))

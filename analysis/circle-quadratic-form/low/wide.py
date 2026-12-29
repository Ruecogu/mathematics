"""Diagnostic rerun for degree ten, retaining broad critical brackets."""
import verify as v
if not __debug__:raise RuntimeError
v.init_tables()
v.prepare('trial')
M=v.M
positive=[(a*M//1000,-(-(a+1)*M//1000)) for a in (309,809)]
broad=[(-h,-l) for l,h in reversed(positive)]+positive
assert all(a<=l<h<=b for (a,b),(l,h) in zip(broad,v.crit[5],strict=True))
v.crit[5]=broad
standard=v.phase
def phase10(*args):
    return standard(*args)[2:]
v.phase=phase10
v.ps=v.ps[2:];v.ds=v.ds[2:];v.gs=v.gs[2:]
state=v.initial()
for a in range(0,v.m//2,256):
    print('wide',a,flush=True)
    v.sweep(state,a,min(a+256,v.m//2))
v.audit('trial',state,v.finish(state))

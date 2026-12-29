"""Check one or two cones by direct lateral principal curvature, without using radial integration by parts."""
import mpmath as m
m.mp.dps = 58
def run(d,alpha,tau,num):
    R=m.sqrt(d+tau)
    angular=m.beta(m.mpf(d)/2,m.mpf('0.5'))
    def cap(g):
        return alpha*m.quad(lambda v:g(alpha*v), [0,1])
    rest=angular-num*cap(lambda t:m.sin(t)**(d-1))
    def G(r):
        k=m.mpf(d+1)/2
        return 2**(k-1)*m.gammainc(k,0,r*r/2)
    def f(r): return r**(d-1)*m.exp(-r*r/2)
    def mass(s):
        return rest*G(s)+num*cap(lambda t:G(s/m.cos(alpha-t))*m.sin(t)**(d-1))-angular*G(R)
    s=m.findroot(mass,(R*m.cos(alpha),R))
    err=abs(mass(s))
    # H=(d-1)sin(alpha)/(rho sin(theta)), dS=rho^d sec(alpha-theta) sin(theta)^(d-1) dtheta dOmega
    lateral=(d-1)*m.sin(alpha)*cap(lambda t:f(s/m.cos(alpha-t))*m.sin(t)**(d-2)/m.cos(alpha-t))
    gap=(d*angular*f(R)-d*rest*f(s)-num*lateral)/(num*f(R))
    pred=tau*m.beta(d,3)*alpha**(d+2)+(m.mpf(d)*(d-1)/4+R*R)*m.beta(d,5)*alpha**(d+4)
    print('caps=%d  d=%d  angle=%s  tau=%s  residual=%s  ratio=%s'%(num,d,m.nstr(alpha,5),m.nstr(tau,5),m.nstr(err,3),m.nstr(gap/pred,14)))
    assert err<m.mpf('1e-47') and gap*pred>0 and abs(gap/pred-1)<12*alpha**2
if __name__=='__main__':
    for d in [2,3,6]:
        for a in map(m.mpf, ['0.04','0.01']):
            for tau in [m.mpf('-0.3'),0,a*a,m.mpf('0.3')]:
                for num in [1,2]:
                    run(d,a,tau,num)

"""Exact integer moments, then a numerical tilt check. Requires mpmath 1.3.0."""
import mpmath as m
from math import comb
m.mp.dps=55
a=1/m.pi-1/m.mpf(4)
b=1/(4*m.pi)
c=1/(16*m.pi)
tc=1/(2*b-a)
def show(x): return m.nstr(x,12)
B=[0]+[(comb(2*i,i)//(i+1))**2 for i in range(1025)]
print('n  mean minus linear  variance minus linear')
pairs=[0]
for i in range(1,len(B)):
    pairs.append(sum(B[k]*B[i-k] for k in range(1,i)))
for n in [8,16,32,64,128,256,512,1024]:
    N=n+1
    den=B[N]
    first=n*pairs[N]
    second=(2*n)*(2*n-1)*sum(pairs[k]*B[N-k] for k in range(1,N))//3
    mean=m.mpf(first)/den
    var=m.mpf((second+first)*den-first**2)/den**2
    print(n,show(mean-2*a*n),show(var-2*a*(1-a)*n))
print('limits',show(6*b),show(6*b*(1-2*a)+12*b**2))
def P(x): return x/16*m.hyper([1,m.mpf('0.5'),m.mpf('0.5')],[2,2],x)
def tilt(t,n):
    # Compute [x^(n+1)](1+tP(x))^(2n+1) via logarithmic differentiation.
    # Use nonnegative t, or -1 with extra precision for cancellation.
    h=[1]+[t*m.mpf(B[j])/16**j for j in range(1,n+2)]
    den=h[-1]*(2*n+1)
    d=[1]
    for k in range(1,n+2):
        d.append(m.fsum(((2*n+2)*j-k)*h[j]*d[k-j] for j in range(1,k+1))/k)
    return d[-1]/den
def estimate(t):
    H=1+t*a
    if t<tc:
        return H**2,(1-2*t*b/H)**-3,0,0
    if t==tc:
        return H**2,H/(2*t*c*m.sqrt(2*m.pi*t*c/H)),1.5,-.5
    r=m.findroot(lambda x:2*t*x*m.diff(P,x)-1-t*P(x),(.1,.8))
    H=1+t*P(r)
    v=t*r*r*m.diff(P,r,2)/H+m.mpf('.25')
    return H**2/r,H/(2*t*r*c*m.sqrt(4*m.pi*v)),1.5,0
print('q, exponential base, ratios of exact-transform evaluation to leading equivalent at orders 32, 128, 512')
for t in [-1,1,tc,24]:
    base,C,u,v=estimate(t)
    vals=[]
    for n in [32,128,512]:
        with m.workdps(120 if t==-1 else 55):
            vals.append(show(tilt(t,n)/(base**n*C*n**u*m.log(n)**v)))
    print(show(1+t),show(base),*vals)

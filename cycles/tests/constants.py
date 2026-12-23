"""All comparisons use rational bounds, no logarithm library."""
from fractions import Fraction as Q

def vertex(p,c):
    assert Q(p)**2*Q(9,2)<Q(c)**2
    print(p,'* sqrt(9/2) <',c)

for p,c in [('2.37134','5.031'),('2.371177','5.031'),('2.37115924','5.030'),
            ('2.25001','4.773'),('2.515457','5.337'),('2.4017','5.095')]:
    vertex(p,c)
assert Q('2.371177')**2*Q(9,2)>Q('5.030')**2

def log_bounds(x):
    assert x>=1
    u=(x-1)/(x+1)
    n=64
    a=2*sum(u**k/k for k in range(1,2*n,2))
    return a,a+2*u**(2*n+1)/((2*n+1)*(1-u*u))

def lt_power(a,b,c):
    assert log_bounds(a)[1]*b < log_bounds(Q(2))[0]*c

for p,t,g in [('2.37134','1.79428','2.515457'),('2.25001','1.85175','2.4017')]:
    p,t,g=map(Q,(p,t,g))
    assert log_bounds(t)[0]*p > 2*log_bounds(Q(2))[1]
    lt_power(2+t+1/t,p/2,g)
    lt_power(Q(9,2),Q(1),g)
    print('t^p > 4 and max(4.5,D(t)^(p/2)) < 2^g for p,t,g',p,t,g)
lt_power(Q('5.553'),Q(1),Q('2.474'))
lt_power(Q('5.70'),Q(1),Q('2.515457'))
# Ratio bound for words avoiding AD, ABCD, ACBD.
a=[1,4,15,56]
for n in range(4,9):a.append(4*a[-1]-a[-2]-2*a[-4])
r=Q('3.7')
assert all(a[k]<=r*a[k-1] for k in range(4,7))
assert 4-1/r-2/r**3<r
print('avoidance counts',a)

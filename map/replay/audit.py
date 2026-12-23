"""Counting identities and rational budgets. Assertions must be enabled."""
from math import comb
from fractions import Fraction as Q
from orders import motz

def catalan(n): return comb(2*n,n)//(n+1)
def motzkin(n): return sum(comb(n,2*j)*catalan(j) for j in range(n//2+1))

def local(n):
    # For a majority of c>=3 there must be >d/3 allowable gaps, since
    # otherwise they could all be given at least three minority ports.
    stats=[0]*4
    for a in range(2,n,2):
        b=n-a
        configs=comb(n,a)*catalan(a//2)*motzkin(b)
        stats[0]+=configs
        stats[1]+=(b%2)*configs
        stats[2]+=configs*((a>=max(3,b))+(b>=max(3,a)))
        if b>=max(3,a) and b%2==0:
            # Select the first loose port in cyclic order along the short
            # arc, then g intervening red ports, second loose, and others.
            # With b>=4 there is at most one such oriented pair.
            stats[3]+=n*sum(comb(n-2-g,b-2) for g in range(3))*catalan((b-2)//2)*catalan(a//2)
    return stats

def splice(m):
    n=len(m)
    assert n>=3
    legal=0
    for i in range(n):
        j=(i+1)%n
        x,y=m[i],m[j]
        if x==j or (m.count(-1)==2 and x==y==-1): continue
        legal+=1
        new=list(m)
        if x>=0: new[x]=y
        if y>=0: new[y]=x
        keep=[a for a in range(n) if a!=i and a!=j]
        assert any(new[a]<0 for a in keep)==(-1 in m)
        active=[]
        for a in keep:
            if new[a]<0: continue
            assert new[a] in keep and new[new[a]]==a
            if new[a]>a: active.append(new[a])
            else: assert active.pop()==a
        assert not active
    assert 2*legal>=n and 3*legal>n
    return legal

def budgets():
    # For every dyadic interval [2^h,2^(h+1)), lg of
    # 8(b+1)^2 b N^5 is <= 14 + 6.5(h+1), b<=8 sqrt N.
    # Its multiplicative increase per step is smaller than sqrt(2).
    for h in (17,20):
        x=Q(14)+Q(13,2)*(h+1)
        assert x*x<64*2**h and (x+Q(13,2))**2<2*x*x
        assert 4*(h+1)**2<2**h
        assert Q(15,4)**2>Q(27,2)
        assert (12*(24+Q(15,8)))**2 < 2**h
    assert Q(5,3)**2<3 and Q(7,8)**2>Q(3,4)
    # Submitted proof.
    assert 1024>=3*(33+48*3) and 4*1024>=3*1024
    assert 2**18 >= 320**2 and 160>=3*48
    assert 16384**2>=2*(1024+3*1024)**2
    assert 1024>3*176 and 16384//16-512>=177
    # Replacement proof.
    assert 400>=3*(33+48*2) and (4*400)**2>=4*2**17
    assert (2048-864)**2>9*2**17
    assert 864**2<9*2**17
    assert 864>=3*(128+24*6)
    assert (2048-864)//8>129
    assert 2048-864>129
    print('both induction budgets passed')

if __name__=='__main__':
    assert __debug__
    totals=[0]*4
    for n in range(3,17):
        row=local(n)
        totals=[a+b for a,b in zip(totals,row)]
        print(n,*row)
        if n==14:
            print('through 14',*totals)
            assert totals==[17370350,3364532,17607215,984916]
    for n in range(3,14):
        assert len(motz(n))==motzkin(n)
        print('majority',n,'matchings',len(motz(n)),'legal splices',sum(map(splice,motz(n))))
    budgets()

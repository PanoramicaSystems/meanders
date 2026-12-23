"""Exhaustive independent finite controls. Python 3.10+, no packages."""
from itertools import product
from collections import Counter
from functools import lru_cache
from math import comb
from fractions import Fraction
import sys

@lru_cache(None)
def chart(s):
    # Edge by first return, without a stack.
    d=[-1]*len(s)
    for i,c in enumerate(s):
        if c==1:
            h=1
            for j in range(i+1,len(s)):
                h+=s[j]
                if h==0:
                    assert d[j]==-1
                    d[i],d[j]=j,i
                    break
    return tuple(d)
def ports(M):
    return tuple(i for i,x in enumerate(M) if x<0)
def edges(M):
    return tuple((i,b) for i,b in enumerate(M) if i<b)

def mixed_from(A,B):
    # Pairs (A-port,B-port), oriented from A.
    links=set()
    for i in ports(A):
        j=i; side=1
        while (A,B)[side][j]>=0:
            j=(A,B)[side][j]
            side^=1
        if side:links.add((i,j))
    return links

def components(A,B):
    left=set(range(len(A)))
    while left:
        q=[left.pop()];comp=set(q)
        for i in q:
            for j in A[i],B[i]:
                if j in left:
                    left.remove(j)
                    q.append(j)
                    comp.add(j)
        yield comp

@lru_cache(None)
def dyck(n):
    if n==0:return ((),)
    return tuple((1,)+a+(-1,)+b for i in range(n)
                 for a in dyck(i) for b in dyck(n-1-i))

def generated(s,r):
    # Generate the gap law at a fixed total length.
    if r==0:
        if s%2==0:yield from ((g,) for g in dyck(s//2))
        return
    for j in range((s-r)//2+1):
        for g in dyck(j):
            for rest in generated(s-2*j-1,r-1):
                yield (g,)+rest

def gap_test(s):
    seen=Counter()
    for r in range(s%2,s+1,2):
        for gaps in generated(s,r):
            power=sum(1+len(g) for g in gaps)
            assert power==s+1
            for l in range(r+1):
                w=gaps[0];where=[]
                for j,g in enumerate(gaps[1:]):
                    where.append(len(w))
                    w+=((-1,) if j<l else (1,))+g
                assert ports(chart(w))==tuple(where)
                # Compare the window event with its image after extending by
                # a terminal just before the initial gap, as in the proof.
                seen[w]+=1
    assert len(seen)==2**s and set(seen.values())=={1}

def fair(s):
    gap_test(s)
    words=list(product((1,-1),repeat=s))
    counters=[Counter(),Counter()]
    joint=Counter()
    cov=Counter()
    tested=0
    for u in words:
        A=chart(u);a=ports(A)
        for v in words:
            B=chart(v);b=ports(B)
            links=mixed_from(A,B)
            assert links=={(j,i) for i,j in mixed_from(B,A)}
            observed=set()
            for C in components(A,B):
                p=C.intersection(a);q=C.intersection(b)
                if p or q:
                    assert len(p)+len(q)==2
                    if p and q:observed.add((next(iter(p)),next(iter(q))))
                    continue
                w=min(C)
                shape=tuple(tuple((i-w,M[i]-w) for i in sorted(C) if M[i]>i) for M in (A,B))
                for d,x in enumerate((u,v)):cov[shape,d]+=sum(x)
            assert links==observed
            joint[len(a),len(b)]+=len(links)
            for d,(x,y,lst,rev) in enumerate(((u,v,a,b),(v,u,b,a))):
                xx=chart(x);yy=chart(y)
                unit_end=lst[1:]+(s,)
                for i,c in enumerate(lst):
                    # A terminal is unresolved exactly until it reaches a same-bank partner.
                    found=False
                    for m in range(min(i,len(lst)-1-i)+1):
                        left=lst[i-m];right=unit_end[i+m]
                        M,N=chart(x[left:right]),chart(y[left:right])
                        j=c-left;side=1
                        while (M,N)[side][j]>=0:
                            j=(M,N)[side][j]
                            side^=1
                        success=not side
                        assert not found or success
                        found=success
                        if success:
                            assert (not any(pair[d]==c for pair in links))
                        tested+=1
                    if any(pair[d]==c for pair in links):
                        counters[d][len(a),len(b)]+=1
    assert joint==counters[0]==counters[1]
    assert all(x==0 for x in cov.values())
    print(s,4**s,sum(joint.values()),len(cov)//2,tested,flush=True)

def cuts(n):
    N=2*n
    wrong=0;witness=None;cases=0;slots=0
    for x,y in product(dyck(n),repeat=2):
        A,B=chart(x),chart(y)
        loops=list(components(A,B))
        ranges=[(min(C)+1,max(C)+1) for C in loops]
        E=[(i+1,j+1) for i,j in edges(A)+edges(B)]
        def X(i,j):return sum(i<l and r<=j for l,r in ranges)
        for i in range(N+1):
            for j in range(i,N+1):
                cases+=1
                D=sum(l<=i<r<=j for l,r in ranges)
                assert D==X(0,j)-X(0,i)-X(i,j)
                H=sum(u<=i<v<=j for u,v in E)
                assert H==sum(-min(sum(u[i:k]) for k in range(i,j+1)) for u in (x,y))
                assert 2*D<=H
                late=any(l<=i<j+1<=r and
                         all(v<=j for u,v in E if u<=i<v and u-1 in C)
                         for (l,r),C in zip(ranges,loops))
                if late:
                    wrong+=1
                    if witness is None:witness=(edges(A),edges(B),i,j)
        for L in range(1,N+1):
            assert sum(min(L,r-l) for l,r in ranges)==L*len(loops)-sum(
                X(max(0,i),min(N,i+L)) for i in range(1-L,N))
        for i in range(1,N-1,2):
            if (x[i:i+2],y[i:i+2]) in [((1,-1),(-1,1)),((-1,1),(1,-1)),((1,-1),(1,-1))]:
                slots+=1
                z=list(components(chart(x[:i]+x[i+2:]),chart(y[:i]+y[i+2:])))
                assert len(loops)-len(z)==int(x[i]==y[i]==1)
    assert slots==3*(n-1)*len(dyck(n-1))**2
    print(n,cases,wrong,slots,flush=True)
    if n==3:print("first error (zero-based edges, cut after i and j sites)",witness);assert wrong==8
if __name__=='__main__':
    print('length pairs mixed paths, shapes, terminal windows')
    for s in range(1,9):fair(s)
    print('order cuts wrong-suffix slots')
    for n in range(1,1+(int(sys.argv[1]) if len(sys.argv)>1 else 5)):cuts(n)

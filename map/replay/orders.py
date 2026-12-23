"""Exhaustive small orders. Python 3.10+, no packages. Run with assertions."""
from itertools import permutations, combinations
from collections import Counter
from functools import cache

def edges(r,s):
    groups=[[] for _ in range(4)]
    for i in range(r):
        for j in range(s):
            v=i*s+j
            if j+1<s: groups[j%2].append((v,v+1))
            if i+1<r: groups[2+i%2].append((v,v+s))
    return groups

def orders(r,s):
    tests=[(*x,*y) for g in edges(r,s) for x,y in combinations(g,2)]
    for p in permutations(range(r*s)):
        for a,b,c,d in tests:
            l,h=sorted((p[a],p[b]))
            if (l<p[c]<h) != (l<p[d]<h): break
        else: yield p

@cache
def motz(n):
    if n==0: return ((),)
    out=[(-1,)+tuple(v+1 if v>=0 else -1 for v in m) for m in motz(n-1)]
    for j in range(1,n):
        for a in motz(j-1):
            for b in motz(n-1-j):
                out.append((j,)+tuple(v+1 if v>=0 else -1 for v in a)+(0,)+
                           tuple(v+j+1 if v>=0 else -1 for v in b))
    return tuple(out)

def paths(m):
    unseen=set(range(len(m[0])))
    parts=[]
    for i in range(len(m[0])):
        if i not in unseen or min(b[i] for b in m)>=0: continue
        if max(b[i] for b in m)<0: return None
        p=[]
        while i>=0:
            p.append(i)
            unseen.remove(i)
            i=next((b[i] for b in m if b[i] in unseen),-1)
        parts.append(tuple(p))
    if not unseen: return parts  # Any unvisited component is a cycle.

def systems(n):
    for a in motz(n):
        for b in motz(n):
            p=paths((a,b))
            if p: yield (a,b),p

def horizontal(p,r,s):
    m=[[-1]*len(p) for _ in range(2)]
    for g,group in enumerate(edges(r,s)[:2]):
        for a,b in group:
            m[g][p[a]]=p[b]
            m[g][p[b]]=p[a]
    return tuple(map(tuple,m))

def rectangle(p,r,s):
    m=horizontal(p,r,s)
    chains=paths(m)
    assert len(chains)==r and all(len(x)==s for x in chains)
    starts=p[::s]
    bits=tuple(x[0] not in starts for x in chains)
    strip=tuple(sorted(starts).index(v) for v in starts)
    return m,bits,strip

def invert(record):
    m,bits,strip=record
    rows=sorted(x[::-1] if bit else x for x,bit in zip(paths(m),bits))
    return sum((rows[j] for j in strip),())

if __name__=='__main__':
    assert __debug__
    strips={1:{(0,)}}
    for n in range(2,11):
        direct=set(orders(1,n))
        strips[n]=direct
        counts=Counter()
        fibre=Counter(horizontal(p,1,n) for p in direct)
        multiplicity=Counter()
        for m,parts in systems(n):
            counts[len(parts)]+=1
            if len(parts)==1:
                x=parts[0]
                valid=[q for q in (x,x[::-1]) if m[0][q[0]]==q[1]]
                assert all(q in direct for q in valid)
                assert fibre.pop(m,0)==len(valid)
                multiplicity[len(valid)]+=1
        assert not fibre and counts[1]==len(direct)
        assert (multiplicity=={1:counts[1]} if n%2 else
                multiplicity=={0:counts[1]//2,2:counts[1]//2})
        print('N',n,'D',list(map(counts.get,range(1,n//2+1))),'fibres',dict(sorted(multiplicity.items())))
    for r,s in [(1,1),(2,2),(2,3),(2,4),(3,3),(2,5)]:
        A=set(orders(r,s))
        B={tuple(p[j*r+i] for i in range(r) for j in range(s)) for p in orders(s,r)}
        assert A==B
        if s>1:
            for p in A:
                rec=rectangle(p,r,s)
                assert rec[2] in strips[r] and invert(rec)==p
                if s%2: assert not any(rec[1][i] != (rec[0][0][x[0]]<0)
                                       for i,x in enumerate(paths(rec[0])))
        print('H',r,s,len(A))

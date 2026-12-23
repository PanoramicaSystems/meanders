"""Exact lower bound on total variance using a disjoint partition into fixed blocks."""
from collections import defaultdict
from fractions import Fraction
import sys

def extend(key, plusA, plusB):
    # Negative labels are old input tips. Output positions in a concatenated
    # list of stacks use labels 0,...,h-1. A's top is at split-1 and B's at split.
    split, pairing=key
    h=len(pairing)
    ia=split-1 if not plusA else h
    ib=split if not plusB else h+1
    old=list(range(h))
    A=old[:split]+[h] if plusA else old[:split-1]
    B=[h+1]+old[split:] if plusB else old[split+1:]
    order=A+B
    new={v:i for i,v in enumerate(order)}
    oldpartners=pairing+(h,h+1)
    p,q=oldpartners[ia],oldpartners[ib]
    closed=(p==ib)
    links=[]
    # The full state must also remember input-input pairs.
    for v in order:
        w=oldpartners[v]
        if v==p: w=q
        if v==q: w=p
        links.append(new.get(w,w))
    return (len(A),tuple(links)),closed,tuple(sorted((p,q))) if p<0 and q<0 else None

def evaluate(n):
    layer={(n,tuple(range(-2*n,0)),()):(1,0,0)}
    for k in range(n):
        nxt=defaultdict(lambda:[0,0,0])
        for (s,P,I),(count,total,sq) in layer.items():
            for a in (0,1):
                for b in (0,1):
                    (t,Q),c,z=extend((s,P),a,b)
                    l=nxt[t,Q,I if z is None else tuple(sorted(I+(z,)))]
                    l[0]+=count
                    l[1]+=total+count*c
                    l[2]+=sq+c*(2*total+count)
        layer=nxt
        assert sum(row[0] for row in layer.values())==4**(k+1)
        gain=sum(Fraction(u*v-t*t,u) for u,t,v in layer.values())/(4**(k+1)*(k+1))
        assert gain>=0
        if k==1: assert gain==Fraction(1,48)
        print(k+1,len(layer),float(gain),gain.numerator*10**9//gain.denominator,flush=True)

if __name__=='__main__':
    evaluate(int(sys.argv[1]) if len(sys.argv)>1 else 8)

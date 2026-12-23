"""Strict-gap injection. The encoder uses cyclic signs. The inverse uses
direct interval tests. Its inputs omit original levels and multiplicities."""
from itertools import combinations
from collections import Counter
import json
from orders import orders,paths

def compositions(n,k):
    for bars in combinations(range(n+k-1),k-1):
        q=(-1,)+bars+(n+k-1,)
        yield tuple(b-a-1 for a,b in zip(q,q[1:]))

def cross(a,b,c,d):
    a,b=sorted((a,b))
    c,d=sorted((c,d))
    return a<c<b<d or c<a<d<b

def encode(p,r,s,extras,stats):
    mult=(0,)*s+extras
    widths=[0]*len(p)
    for v,m in zip(p,mult): widths[v]=2*m+1
    base=[0]
    for w in widths: base.append(base[-1]+w)
    n=base[-1]
    rows=[[] for _ in range(r)]
    for t,v in enumerate(p):
        i,j=divmod(t,s)
        block=list(range(base[v],base[v+1]))
        if i and j+1<s and mult[t]:
            u,w=p[t-s:t-s+2]
            positive=(u-v)%len(p)<(w-v)%len(p)
            stats['plus' if positive else 'minus']+=1
            if not positive: block.reverse()
        rows[i].extend(block)
    pairs=[[-1]*n for _ in range(2)]
    for row in rows:
        for j,(a,b) in enumerate(zip(row,row[1:])):
            pairs[j%2][a]=b
            pairs[j%2][b]=a
    for bank in pairs:
        stack=[]
        for i,j in enumerate(bank):
            if j<0: continue
            if i<j: stack.append(j)
            else: assert stack.pop()==i
        assert not stack
    parts=paths(pairs)
    assert len(parts)==r
    starts=[row[0] for row in rows]
    bits=[x[0] not in starts for x in parts]
    strip=[sorted(starts).index(v) for v in starts]
    assert all(not cross(strip[i],strip[i+1],strip[j],strip[j+1])
               for i in range(r-1) for j in range(i+2,r-1,2))
    return json.dumps([pairs,bits,strip],separators=(',',':'))

def decode(serial,s,stats):
    pairs,bits,strip=json.loads(serial)
    rows=sorted(x[::-1] if b else x for x,b in zip(paths(pairs),bits))
    prev=rows[strip[0]]
    assert len(prev)==s
    selected=list(prev)
    counts=[]
    for k in strip[1:]:
        row=rows[k]
        cur=[]
        t=0
        for j in range(s-1):
            start=t
            while abs(row[t]-row[t+1])==1:
                if not cross(row[t],prev[j],row[t+1],prev[j+1]):
                    stats['genuine_adjacent']+=1
                    break
                t+=2
            counts.append((t-start)//2)
            cur.append(row[t])
            t+=1
        assert (len(row)-t)%2==1
        counts.append((len(row)-t-1)//2)
        cur.append(row[-1])
        prev=cur
        selected.extend(prev)
    rank={x:i for i,x in enumerate(sorted(selected))}
    return tuple(rank[x] for x in selected),tuple(counts)

def run(r,s,h):
    stats=Counter()
    for p in orders(r,s):
        stats['maps']+=1
        for m in range(h+1):
            for x in compositions(m,(r-1)*s):
                rec=encode(p,r,s,x,stats)
                assert decode(rec,s,stats)==(p,x)
                stats['restored']+=1
    print((r,s,h),dict(stats),flush=True)

if __name__=='__main__':
    assert __debug__
    for a in [(2,2,10),(2,3,6),(2,4,4),(3,2,5),(3,3,3),(4,2,3),(2,5,2)]:
        run(*a)

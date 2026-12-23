"""Independent small oracles. No band-DP imports. Darts 4v and 4v+2
are red, the odd darts blue. All drawings are represented by cyclic orders.
"""
from collections import Counter
from itertools import combinations, permutations, product
from math import comb, factorial, prod

def pairings(xs,planar=False):
    if not xs:
        yield ()
    else:
        x = xs[0]
        for i in range(1,len(xs),2 if planar else 1):
            edge = ((x,xs[i]),)
            if planar:
                for a in pairings(xs[1:i],True):
                    for b in pairings(xs[i+1:],True):
                        yield edge+a+b
            else:
                for a in pairings(xs[1:i]+xs[i+1:]):
                    yield edge+a

def components(n,edges):
    labels = list(range(n))
    for x,y in edges:
        a,b = labels[x],labels[y]
        if a != b:
            labels = [a if c==b else c for c in labels]
    return len(set(labels))

def closed(n):
    bank = list(pairings(tuple(range(2*n)),True))
    assert len(bank) == comb(2*n,n)//(n+1)
    counts = Counter(components(2*n,x+y) for x,y in product(bank,repeat=2))
    return tuple(counts[i] for i in range(1,n+1))

def foldings(n):
    ans = Counter()
    ordered = Counter()
    for p in permutations(range(n)):
        for i in range(n-1):
            a,b = sorted(p[i:i+2])
            if any((a<p[j]<b) != (a<p[j+1]<b) for j in range(i+2,n-1,2)):
                break
        else:
            ans[tuple(sorted((p[0],p[-1])))] += 1
            ordered[p[0],p[-1]] += 1
    for i,j in combinations(range(n),2):
        assert ordered[i,j] == ordered[j,i] == ans[i,j]//2
    return ans

def partitions(n,m=1):
    if not n:
        yield ()
    for a in range(m,n+1):
        for b in partitions(n-a,a):
            yield (a,)+b

def cycles(mapping):
    unseen = set(mapping)
    k = 0
    while unseen:
        x = next(iter(unseen))
        k += 1
        while x in unseen:
            unseen.remove(x)
            x = mapping[x]
    return k

def tour_test(n,rot,rev,stats,planar=True):
    """Check ALL lower-incidence choices, including parallel candidates."""
    distance = {0:0}
    queue = [0]
    discovery = {0:None}
    def ordered(v,dart):
        row = rot[v]
        if dart is None:
            return row
        i = row.index(dart)
        return row[i+1:]+row[:i]
    for v in queue:
        for x in ordered(v,discovery[v]):
            y = rev[x]
            u = y//4
            if u not in distance:
                queue.append(u)
                discovery[u] = y
                distance[u] = distance[v]+1
    assert len(distance)==n
    options = [[x for x in rot[v] if distance[rev[x]//4]+1 == distance[v]]
               for v in range(1,n)]
    mass = 0
    hits = 0
    for parents in product(*options):
        stats['trees'] += 1
        parent = (None,)+parents
        mass += prod(12//len(row) for row in options)
        stubs = []
        def dfs(v):
            for x in ordered(v,parent[v]):
                y = rev[x]
                if parent[y//4]==y:
                    dfs(y//4)
                else:
                    stubs.append(x)
        dfs(0)
        seen = set()
        stack = []
        passes = True
        for x in stubs:
            y = rev[x]
            if y in seen:
                if planar:
                    assert stack.pop() == y
            else:
                if distance[x//4] < distance[y//4]:
                    passes = False
                if planar:
                    stack.append(x)
            seen.add(x)
        assert not stack and len(seen)==len(rev)-2*(n-1)
        assert passes == all(parent[v] == discovery[v] for v in range(n))
        hits += passes
    assert hits == 1 and mass == 12**(n-1)
    stats['labelled_maps'] += 1

def maps(n,strip,audit=False):
    """Enumerate arbitrary blue pairings, test connectivity and Euler's formula."""
    z,bits,stats = Counter(),Counter(),Counter()
    for first in range(1,n+1):
        for rest in partitions(n-first):
            lengths = (first,)+rest
            symmetry = prod((2*k)**m*factorial(m) for k,m in Counter(rest).items())
            block = []
            red = {}
            for j,k in enumerate(lengths):
                s = len(block)
                block += [j]*k
                for i in range(k):
                    x,y = 4*(s+i),4*(s+(i+1)%k)+2
                    red[x],red[y] = y,x
            local,marked = Counter(),Counter()
            for ends in (combinations(range(n),2) if strip else [()]):
                for omit in product((1,3),repeat=len(ends)):
                    missing = {4*v+t for v,t in zip(ends,omit)}
                    rot = [tuple(x for x in range(4*v,4*v+4) if x not in missing)
                           for v in range(n)]
                    sigma = {a:b for row in rot for a,b in zip(row,row[1:]+row[:1])}
                    blue = tuple(x for x in sigma if x%2)
                    for pairs in pairings(blue):
                        stats['candidates'] += 1
                        if len(lengths)>1 and components(len(lengths),
                            ((block[x//4],block[y//4]) for x,y in pairs)) != 1:
                            continue
                        rev = red.copy()
                        for x,y in pairs:
                            rev[x],rev[y] = y,x
                        if cycles({x:sigma[y] for x,y in rev.items()}) != 2+len(rev)//2-n:
                            continue
                        if audit:
                            tour_test(n,rot,rev,stats)
                        k = components(n,((x//4,y//4) for x,y in pairs))-int(strip)
                        local[len(lengths),k,0] += 1
                        if strip and ends[0]==0 and ends[1]<first:
                            for flags in product((0,1),repeat=len(rest)):
                                d = ends[1]+sum(a*b for a,b in zip(rest,flags))
                                marked[len(lengths),k,d] += 1
            for subtotal,total in ((local,z),(marked,bits)):
                for key,val in subtotal.items():
                    assert val%symmetry==0
                    total[key] += val//symmetry
    return z,bits,stats

if __name__ == '__main__':
    for n in range(2,7):
        for s in ([False,True] if n%2==0 else [True]):
            z,m,stats = maps(n,s,True)
            print(n,'strip' if s else 'closed',dict(stats),sum(z.values()),sum(m.values()))

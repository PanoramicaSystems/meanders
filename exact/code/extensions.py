"""Separate, definition-level checks of the optional refinements.
No claim to implement the full extended band counter.
"""
from collections import Counter
from itertools import product
from functools import cache
from math import comb
from oracle import components, pairings

@cache
def partial(a,b):
    if a>=b:
        return ((),)
    ans = list(partial(a+1,b))
    for i in range(a+1,b):
        for x,y in product(partial(a+1,i),partial(i+1,b)):
            ans.append(((a,i),)+x+y)
    return tuple(ans)

def boundary(n,top,bot):
    """Faces by dart permutations. Faces are named at the corner BEFORE a dart."""
    rev = {}
    for i in range(n):
        x,y = 4*i,4*((i+1)%n)+2
        rev[x],rev[y] = y,x
    for bank,side in ((top,1),(bot,3)):
        for i,j in bank:
            x,y = 4*i+side,4*j+side
            rev[x],rev[y] = y,x
    rot = [tuple(x for x in range(4*i,4*i+4) if x in rev) for i in range(n)]
    succ = {a:b for row in rot for a,b in zip(row,row[1:]+row[:1])}
    face = {}
    for x in rev:
        y = x
        while y not in face:
            face[y] = x
            y = succ[rev[y]]
    exterior = {face[2],face[succ[2]]}
    assert len(exterior)==2 and len(set(face.values()))==2+len(top)+len(bot)
    # Use the canonical tree of the full rotation, not the obvious red path.
    q = [0]
    par = {0:None}
    def slots(v):
        x = 0 if not v else succ[par[v]]
        for _ in range(len(rot[v])-int(v!=0)):
            yield x
            x = succ[x]
    for v in q:
        for x in slots(v):
            y = rev[x]
            if y//4 not in par:
                par[y//4] = y
                q.append(y//4)
    seen = set()
    reps,wrong = [face[0]],[face[0]]
    def visit(v):
        for x in slots(v):
            y = rev[x]
            if par[y//4]==y:
                visit(y//4)
            elif y not in seen:
                seen.add(x)
                reps.append(face[succ[x]])
                wrong.append(face[x])
    visit(0)
    assert len(set(reps))==len(reps)==len(set(face.values()))
    assert len(set(wrong))<len(reps)
    exposed = True
    touched = set()
    for bank,side in ((top,1),(bot,3)):
        for v in range(n):
            if 4*v+side not in rev:
                visible = face[4*v+(2 if side==1 else 0)] in exterior
                assert visible == (not any(a<v<b for a,b in bank))
                exposed &= visible
        for a,b in bank:
            x = 4*a+side
            outside = bool({face[x],face[succ[x]]}&exterior)
            assert outside == (not any(c<a<b<d for c,d in bank))
            if outside:
                touched.update((a,b))
    return exposed,touched

def from_words(n):
    # Direct stack execution, separate from partial matching generation.
    def bank(mask):
        edges = []
        stack = []
        failed = False
        for i in range(n):
            if mask>>i&1:
                stack.append(i)
            elif stack:
                edges.append((stack.pop(),i))
            else:
                failed = True
        return tuple(edges),failed
    data = [bank(mask) for mask in range(1<<n)]
    S = U = 0
    for (p,f),(q,g) in product(data,repeat=2):
        if components(n,p+q)==n-len(p)-len(q):
            S += 1
            U += int(not f and not g)
    return U,S

def faces(n):
    S = U = opened = tame = 0
    for p,q in product(partial(0,n),repeat=2):
        exposed,touched = boundary(n,p,q)
        a,b = n-2*len(p),n-2*len(q)
        if a==b==0 and components(n+1,p+q+tuple((v,n) for v in touched))==1:
            tame += 1
        if exposed and components(n,p+q)==n-len(p)-len(q):
            U += 1
            S += (a+1)*(b+1)
            opened += int(a+b==2 and a>=1)
    assert (U,S)==from_words(n)
    print('faces',n,'partial pairs',len(partial(0,n))**2,'U,S,open,tame',U,S,opened,tame)

def cuts(n):
    N = 2*n
    bank = list(pairings(tuple(range(N)),True))
    labels = {}
    for bits in product((0,1),repeat=N):
        if bits[0] and not bits[-1] and sum(a<b for a,b in zip(bits[-1:]+bits,bits))==1:
            assert sum(bits) not in labels
            labels[sum(bits)] = bits
    assert len(labels)==N-1
    histogram = Counter()
    for p,q in product(bank,repeat=2):
        j = components(N,p+q)
        heights = [sum(bits[a]!=bits[b] for a,b in p+q)
                   for i,bits in sorted(labels.items())]
        assert heights==[sum(a<i<=b for a,b in p+q) for i in range(1,N)]
        assert sum(heights)==sum(b-a for a,b in p+q)
        histogram[j,tuple(heights)] += 1
    print('cuts',N,'joint cells',len(histogram),'sum of spans',
          sum(sum(h)*v for (_,h),v in histogram.items()))

def rainbow(n):
    row = Counter()
    R = tuple((i,2*n-1-i) for i in range(n))
    for P in pairings(tuple(range(2*n)),True):
        j = components(2*n,P+R)
        h = sum(i<n<=k for i,k in P)
        # Fold onto path vertices, using side 0 for the forward traversal.
        def stub(i):
            return (min(i,2*n-1-i),int(i>=n))
        rev = {}
        for i,k in P:
            x,y = stub(i),stub(k)
            rev[x],rev[y] = y,x
        seen = set()
        count = charge = 0
        for x in rev:
            if x in seen:
                continue
            count += 1
            while x not in seen:
                y = rev[x]
                seen.update((x,y))
                charge += x[1]!=y[1]
                x = y[0],1-y[1]
        assert (j,h)==(count,charge)
        row[j,h] += 1
    assert sum(row.values())==comb(2*n,n)//(n+1)
    print('rainbow',n,'connected winding',[row[1,k] for k in range(n%2,n+1,2)])

if __name__=='__main__':
    for n in range(1,7):
        cuts(n)
    for n in range(2,9):
        faces(n)
    for n in range(1,11):
        rainbow(n)

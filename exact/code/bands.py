"""Exact contour-band dynamic program. Python 3.10+, standard library only.
N is the vertex count (twice the order for closed systems).
Signed incidences: +/-1 red unmarked, +/-2 red with bit 1, +/-3 blue.
4 is plain blue. Zero is reserved for the synthetic root parent.
"""
from collections import Counter
from functools import cache
from itertools import product
from math import comb
import sys

def flip(x):
    return x if x == 4 else -x

def charge(x):
    s = 1 if x > 0 else -1
    return (s, 0) if abs(x) <= 2 else (0, s if abs(x) == 3 else 0)

@cache
def vertices(model, parent, end):
    """All cyclic lists based at root dart or at specified parent incidence."""
    root = not parent
    bits = model == 'ends'
    if end and model == 'closed' or bits and root and not end:
        return ()
    colors = ('rrb','rbr','brr') if end else ('rbrb','brbr')
    rows = []
    for pattern in colors:
        if root and pattern[0] != 'r':
            continue
        for s, t, bit in product((1,-1), (4,) if end else
                ((3,-3) if model == 'closed' else (3,-3,4)),
                ((1,) if root else (0,1)) if bits else (0,)):
            red = iter((s*(1+bit), -s*(1+(bit ^ int(bits and end)))))
            blue = iter((t,flip(t)))
            full = tuple(next(red) if c == 'r' else next(blue) for c in pattern)
            if not root and full[0] != parent:
                continue
            slots = full if root else full[1:]
            # The earlier incidence of a color contributes iff both are listed.
            rx = s if root or pattern[0] != 'r' else 0
            by = charge(t)[1] if root or pattern[0] != 'b' else 0
            rows.append((slots,rx,by,full.count(2)))
    assert len(set(rows)) == len(rows)
    return tuple(rows)

def diff_vector(h,r,level):
    j = level % h
    return tuple(0 if r >> (p+1) != j >> (p+1) else
                 (1 if (j ^ r) & (1 << p) == 0 else -1)
                 for p in range(h.bit_length()-1))

def won(r,vec):
    return all(x <= -((r >> p) & 1) for p,x in enumerate(vec))

def add(x,y):
    return tuple(a+b for a,b in zip(x,y,strict=True))

EMPTY = frozenset()

def surround(w,g,z,f):
    """Profile for (ordinary, w, ordinary), z."""
    m = len(w)
    if not m:
        return z,f
    return w+z, g | {(0,m)} | {(i+m,j+m) for i,j in f}

def prepend(marker,w,g):
    return (marker,)+w, frozenset((i+1,j+1) for i,j in g)

def cross(e,f):
    a,b = e
    c,d = f
    return a<c<b<d or c<a<d<b

def decode(profiles):
    """Return (ordered gap positions, marked pairs, exponents) or None.
    Inputs are locally valid profiles. No expanded matching is available.
    """
    if not profiles or any(not w for w,_ in profiles[1:]):
        return None
    cursor = [0]*len(profiles)
    gaps,marked,waiting = {},[],[]
    rx = by = 0
    class Invalid(Exception):
        pass
    def visit(k,parent):
        nonlocal rx,by
        if k >= len(profiles):
            raise Invalid
        w = profiles[k][0]
        if k:
            if cursor[k] == len(w) or w[cursor[k]] != ('I',flip(parent)):
                raise Invalid
            cursor[k] += 1
        while True:
            i = cursor[k]
            gaps[k,i] = len(gaps)+2*len(marked)+len(waiting)
            if i == len(w):
                if k:
                    raise Invalid
                return
            token,x = w[i]
            cursor[k] += 1
            pos = gaps[k,i]+1
            if token == 'O' and k:
                return
            if token == 'D':
                visit(k+1,x)
            elif token == 'A' and k:
                waiting.append((k,x,pos))
            elif token == 'B' and waiting:
                b,y,u = waiting.pop()
                if b != k+1 or x != flip(y):
                    raise Invalid
                marked.append((u,pos))
                a,b = charge(y)
                rx += a
                by += b
            else:
                raise Invalid
    try:
        visit(0,0)
        if waiting or any(i != len(p[0]) for i,p in zip(cursor,profiles)):
            return None
        support = [[(gaps[k,i],gaps[k,j]) for i,j in g]
                   for k,(_,g) in enumerate(profiles)]
    except (Invalid,KeyError):
        return None
    return support,marked,(rx,by)

def admissible(decoded, *, between=True, boundary=True):
    if decoded is None:
        return False
    groups,marked,_ = decoded
    for i,links in enumerate(groups):
        for e in links:
            if boundary and any(cross(e,f) for f in marked):
                return False
            if between and any(cross(e,f) for row in groups[:i] for f in row):
                return False
    return True

def controller(model,lo,hi,h,r):
    """Memoized first-partner recursion, with an outside closing request.
    A state S is (stack, unused vertices, unused ends, pending forest roots,
    required A multiset, unused D and B quotas). An answer includes the
    residual state *after* its requested close, which is not in the profile.
    No outside requests are stored in stack frames.
    """
    delta = [diff_vector(h,r,z) for z in range(lo,hi+1)]
    zero = (0,)*len(delta[0])
    flat = model != 'closed'   # all closed faces have even degree
    @cache
    def run(S,stop):
        stack,v,e,roots,aa,d,b = S
        out = Counter()
        if v < len(roots) or v < e:
            return out
        # Each pending root has 3 slots, each other new vertex uses a slot
        # and creates 3. Synthetic root has one more. Ends lose a slot.
        free = sum(map(len,stack))+2*v+len(roots)+int(roots==(0,))-e
        unmatched = free-len(aa)-d-b
        if unmatched < int(stop is not None) or (stop is None and unmatched%2):
            return out
        def step(T,marker=None,weight=None):
            for (U,w,g,c,x,y,l),n in run(T,stop).items():
                if marker:
                    w,g = prepend(marker,w,g)
                if weight:
                    z,a,f,j = weight
                    c,x,y,l = add(c,delta[z]),x+a,y+f,l+j
                out[U,w,g,c,x,y,l] += n
        def start(base,parent,rest,marker):
            for end in range(min(e,1)+1):
                for slots,x,y,l in vertices(model,parent,end):
                    step((base+(slots,),v-1,e-end,rest,aa,d,b),marker,
                         (len(base),x,y,l))
        if not stack:
            if roots:
                p = roots[0]
                start((),p,roots[1:],('I',p) if p else None)
            elif not (v or aa or d or b or stop):
                out[S,(),EMPTY,zero,0,0,0] = 1
            return out
        if not stack[-1]:
            step((stack[:-1],v,e,roots,aa,d,b),
                 ('O',0) if lo and len(stack)==1 else None)
            return out
        z = lo+len(stack)-1
        x = stack[-1][0]
        tail = stack[:-1]+(stack[-1][1:],)
        T = (tail,v,e,roots,aa,d,b)
        if z < hi and v > len(roots):
            start(tail,flip(x),roots,None)
        if z == hi:
            if d:
                step((tail,v,e,roots,aa,d-1,b),('D',x))
            if b:
                step((tail,v,e,roots,aa,d,b-1),('B',x))
        if z == lo and x in aa:
            i = aa.index(x)
            step((tail,v,e,roots,aa[:i]+aa[i+1:],d,b),('A',x))
        if stop is not None and stop[0] == x and (stop[1]-z == 1 or
                                                   (flat and stop[1] == z)):
            out[T,(),EMPTY,zero,0,0,0] += 1
        if unmatched >= 2+int(stop is not None) and (flat or z>lo):
            a,f = charge(x)
            for (U,w,g,c,i,j,l),n in run(T,(flip(x),z)).items():
                for (V,q,t,u,k,m,o),count in run(U,stop).items():
                    word,graph = surround(w,g,q,t)
                    out[V,word,graph,add(c,u),i+k+a,j+m+f,l+o] += n*count
        return out
    return run

def inputs(word):
    roots = tuple(flip(x) for t,x in word if t=='D')
    aa = tuple(sorted(flip(x) for t,x in word if t=='B'))
    return roots,aa

def transform(poly):
    """Invert X=t^2+t^-2 in first coordinate of a Laurent coefficient table.
    Subtract entire powers and test the negative and odd exponents too.
    """
    acc = Counter(poly)
    res = Counter()
    for i in range(max((x for x,*_ in acc),default=0)//2,-1,-1):
        for (a,b,l),value in list(acc.items()):
            if value and a == 2*i:
                assert value > 0
                res[b,i,l] = value
                for j in range(i+1):
                    acc[2*i-4*j,b,l] -= value*comb(i,j)
    assert not any(acc.values()), acc
    return res

def invert(poly,strip):
    ans = transform(transform(poly))
    if strip:
        shifted = Counter()
        for (i,j,l),v in ans.items():
            for k in range(j+1):
                shifted[i,k,l] += (-1)**(j-k)*comb(j,k)*v
        assert all(v>=0 for v in shifted.values())
        ans = +shifted
    return ans

def count(N,model='closed',h=None,verbose=False):
    """Return exact polynomial in red cycles, blue cycles and red one-bits.
    'ends' requires the root to be an endpoint. 'strip' is unrestricted.
    """
    if model not in ('closed','strip','ends') or N<2 or (model=='closed' and N%2):
        raise ValueError('use even N >= 2 for closed and N >= 2 for strips')
    if h is None:
        h = 1 << (((N-1).bit_length()+1)//2)
    if h<=0 or h & (h-1):
        raise ValueError('width must be a power of two')
    K = 4*(N//h)
    E = 0 if model=='closed' else 2
    polynomial = Counter()
    for r in range(h):
        # Partial product indexed by profile tuple and TOTAL statistics.
        initial = ((),0,0,(0,)*(h.bit_length()-1),0,0,0)
        layer = Counter({initial:1})
        lo,hi = 0,min(r,N-1)
        while layer and lo<N:
            run = controller(model,lo,hi,h,r)
            nxt = Counter()
            @cache
            def combine(ps):
                dec = decode(ps)
                return dec[2] if admissible(dec) else None
            @cache
            def choices(roots,aa,left,ends,budget):
                result = []
                for v in range(len(roots),left+1):
                    if hi==lo and v!=len(roots):
                        continue
                    more = left-v
                    if more and (hi==N-1 or v<len(roots)+hi-lo):
                        continue
                    for e in range(max(0,ends-more),min(ends,v)+1):
                        if not lo and model=='ends' and not e:
                            continue
                        for d in (range(1,min(more,budget)+1) if more else [0]):
                            # All cuts have degree sum even except for end vertices.
                            for b in (range((ends-e-d)%2,min(budget-d,4*more-(ends-e)-d)+1,2)
                                      if more else [0]):
                                for (_,w,g,c,x,y,l),n in run(((),v,e,roots,aa,d,b),None).items():
                                    result.append((v,e,(w,g),c,x,y,l,n))
                return result
            for (ps,u,f,C,X,Y,L),weight in layer.items():
                roots,aa = inputs(ps[-1][0]) if ps else ((0,),())
                used = sum(t in ('B','D') for w,_ in ps for t,_ in w)
                for v,e,profile,c,x,y,l,n in choices(roots,aa,N-u,E-f,K-used):
                    total = add(C,c)
                    rest = N-u-v
                    if any(a-rest > -((r>>p)&1) for p,a in enumerate(total)):
                        continue
                    pp = ps+(profile,)
                    if rest:
                        nxt[pp,u+v,f+e,total,X+x,Y+y,L+l] += weight*n
                    else:
                        assert won(r,total) and f+e==E
                        charge_pair = combine(pp)
                        if charge_pair is not None:
                            i,j = charge_pair
                            polynomial[X+x+i,Y+y+j,L+l] += weight*n
            if verbose:
                print('residue',r,'levels',lo,hi,'subproblems',run.cache_info().currsize,
                      'prefix entries',len(nxt),'tested tuples',combine.cache_info().currsize,flush=True)
            layer = nxt
            run.cache_clear()
            choices.cache_clear()
            combine.cache_clear()
            lo,hi = hi+1,min(N-1,hi+h)
    return invert(polynomial,model!='closed')

def summary(N,model,z):
    if model == 'closed':
        return tuple(z[1,j,0] for j in range(1,N//2+1))
    if model == 'strip':
        return z[1,0,0]
    row = tuple(z[1,0,d] for d in range(1,N))
    assert N*sum(row)%2 == 0
    return row,N*sum(row)//2

if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('model',choices=['closed','strip','ends'])
    parser.add_argument('N',type=int)
    parser.add_argument('--width',type=int)
    parser.add_argument('-v',action='store_true')
    args = parser.parse_args()
    z = count(args.N,args.model,args.width,args.v)
    print('Z',sorted(z.items()))
    print('result',summary(args.N,args.model,z))

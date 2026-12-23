"""Recursive link-to-sign transform and inverse. Vector entries are Laurent polynomials."""
from collections import Counter,defaultdict
from itertools import product
from functools import cache
from disks import examples, Map, subsets, direct, orient, sign
from bracket import walk

@cache
def words(n):
    if n==0:return [()]
    return [(1,)+u+(-1,)+v for k in range(0,n,2) for u in words(k) for v in words(n-2-k)]

def split(word):
    h=0
    for j,a in enumerate(word):
        h+=a
        if h==0:return word[1:j],word[j+1:]
    raise ValueError('not balanced')

def forward(n,T):
    if n==0:return T
    buckets=defaultdict(Counter)
    for (w,h),c in T.items():
        if not c:continue
        a,b=split(w)
        k=len(a)
        if len(a)<len(b):a,b=b,a
        buckets[k,b][a,h]+=c
    mid=defaultdict(Counter)
    for (k,b),D in buckets.items():
        for (s,h),c in forward(n-2-len(b),D).items():
            mid[k,s][b,h]+=c
    out=Counter()
    for (k,s),D in mid.items():
        for (r,h),c in forward(n-2-len(s),D).items():
            x,y=(s,r) if len(s)==k else (r,s)
            for i in (-1,1):out[(i,)+x+(-i,)+y,h+i]+=c
    return out

def project(T,n):
    return Counter({(s,h-n//2):c for (s,h),c in T.items() if c and walk(s)[1]==[]})

def inverse(n,T):
    # v = sum (I - normalized projection)^r normalized(T)
    D=project(T,n)
    out=Counter()
    for _ in range(n*n+2):
        if not D:return Counter({k:v for k,v in out.items() if v})
        out.update(D)
        D.subtract(project(forward(n,D),n))
        D=Counter({k:v for k,v in D.items() if v})
    assert False,'nilpotence failed'

def synthetic(n):
    U=Counter()
    direct_spin=Counter()
    for i,w in enumerate(words(n)):
        pairs=walk(w)[0]
        c=(-1)**i*(i+7)
        U[w,i%5-2]+=c
        for (s,_,_,h),v in orient(n,pairs,[0]*n,0,0,0).items():
            direct_spin[s,h+i%5-2]+=v*c
    T=forward(n,U)
    assert T==direct_spin and inverse(n,T)==U
    print(n,'endpoints',len(U),'matchings',len(T),'Laurent slots')

def check_disk(g,S):
    # Compare inversion with component labels, separately for each degree, size and weight.
    w=g.order(S,False,3)
    grouped=defaultdict(Counter)
    for (s,m,z,h),c in g.oracle(S,w).items():
        grouped[tuple(map(abs,s)),m,z][tuple(a for a in s if abs(a)==1),h]+=c
    got={key:inverse(key[0].count(1),D) for key,D in grouped.items()}
    ans=defaultdict(Counter)
    V=set().union(*S)
    for H in subsets(S):
        d,labels,k,z=direct(V,H,g.W)
        if any(x>2 or (x==1 and v not in w) for v,x in d.items()):continue
        seen=set()
        a=[]
        for v in w:
            if d[v]==1:
                a.append(1 if labels[v] not in seen else -1)
                seen.add(labels[v])
        loops=k-len(V)+len(d)-len(seen)
        key=tuple(d[v] for v in w),len(H),z
        # Expand (t^2+t^-2)^loops by independent signs.
        for u in product((-2,2),repeat=loops):ans[key][tuple(a),sum(u)]+=1
    assert got==ans
    return len(got)

if __name__=='__main__':
    for n in range(0,15,2):synthetic(n)
    count=groups=0
    for name,faces in examples():
        g=Map(faces)
        for j,S in enumerate(g.cuts):
            if len(g.E)<=6 or j%29==0:
                groups+=check_disk(g,S)
                count+=1
    print('recovered',count,'disk tables in',groups,'degree/size/weight groups')

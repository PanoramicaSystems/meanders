"""Independent sphere-cut contraction tests, Python 3.10+. No nonstandard packages.
Each table key is (word, selected edges, weight, Laurent exponent).
Faces give the embedding. Use radial cycles found by enumeration, not a width solver.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import comb

def adj(w):
    return zip(w, w[1:]+w[:1])

def edge(a,b):
    return tuple(sorted((a,b)))

def subsets(S):
    for k in range(len(S)+1):
        for t in combinations(sorted(S),k):
            yield frozenset(t)

def direct(V,S,W):
    """Return degrees and components, including singletons, by component relabeling."""
    label={v:v for v in V}
    d=Counter()
    for e in S:
        a,b=e
        d.update(e)
        u,v=label[a],label[b]
        label={z:u if y==v else y for z,y in label.items()}
    return d,label,len(set(label.values())),sum(W[e] for e in S)

def brute(V,E,W):
    cycles=Counter()
    rk=Counter()
    for S in subsets(E):
        d,_,k,w=direct(V,S,W)
        rk[len(S),w,k]+=1
        if all(x==2 for x in d.values()):
            cycles[len(S),w,k-len(V)+len(d)]+=1
    return cycles,rk

def poly(table):
    """Descending triangular inverse. Check the entire Laurent polynomial."""
    A=Counter()
    B=Counter()
    for (word,n,w,h),c in table.items():
        assert not word
        A[n,w,h]+=c
    for n,w,h in sorted(list(A),reverse=True):
        if h<0 or not A[n,w,h]:continue
        assert h%2==0 and A[n,w,h]>0
        k=h//2
        v=B[n,w,k]=A[n,w,h]
        for i in range(k+1):
            A[n,w,h-4*i]-=v*comb(k,i)
    assert not any(A.values())
    return B

def reorder(T,old,new,bug=False):
    assert len(old)==len(new) and set(old)==set(new)
    for direction in [1,-1]:
        w=old[::direction]
        j=w.index(new[0])
        if w[j:]+w[:j]==new:break
    else:raise AssertionError((old,new))
    out=Counter()
    for (s,n,z,h),c in T.items():
        s=s[::direction]
        out[s[j:]+s[:j],n,z,h*direction-(0 if bug else 2*sum(sign(i) for i in s[:j]))]+=c
    return out

def sign(i):
    return i if abs(i)==1 else 0

def combine(a,b,keep=False):
    if a==-b and abs(a)==1:return 2,a
    if not a or not b:
        if keep or abs(a+b)!=1:return a+b,0
    return None

def merge(A,B,f,i,j,bug=False,forced=None):
    # Independent scalar expansion of the product. F goes from j to i on the left.
    out=Counter()
    for (s,n,z,h),c in A.items():
        for (t,m,y,k),d in B.items():
            e=h+k
            for pos in range(f):
                ans=combine(s[-pos-1],t[pos])
                if ans is None or (forced and ans[0]!=forced.get(pos,ans[0])):break
                e+=ans[1]
            else:
                u=s[:len(s)-f]
                v=t[f:]
                if j:
                    ans=combine(u[-1],v[0],True)
                    if ans is None:continue
                    u=u[:-1]+(ans[0],)
                    v=v[1:]
                    e+=ans[1]
                if i:
                    # Last right position goes to front, then the adjacent pair fuses.
                    ans=combine(v[-1],u[0],True)
                    if ans is None:continue
                    e+=ans[1]+(0 if bug else 2*sign(v[-1]))
                    u=(ans[0],)+u[1:]
                    v=v[:-1]
                out[u+v,n+m,z+y,e]+=c*d
    return out

class Map:
    def __init__(self,faces):
        # Nonnegative labels are vertices. Negative labels are face centres.
        self.V=frozenset().union(*faces)
        self.corner={}
        darts=[]
        for t,w in enumerate(faces,1):
            assert len(w)==len(set(w))>=3
            darts.extend(adj(w))
            for i,v in enumerate(w):
                self.corner[v,-t]=frozenset([edge(v,w[i-1]),edge(v,w[(i+1)%len(w)])])
        self.E=frozenset(edge(*d) for d in darts)
        assert len(darts)==len(set(darts))==2*len(self.E)
        assert len(self.V)+len(faces)==2+len(self.E)
        self.W={e:(i*i+2*i)%4 for i,e in enumerate(sorted(self.E))}
        self.cuts={}
        for S in subsets(self.E):
            if S and len(S)<len(self.E):
                C={p for p,X in self.corner.items() if len(X&S)==1}
                nbr=defaultdict(list)
                for a,b in C:
                    nbr[a].append(b)
                    nbr[b].append(a)
                if not C or any(len(x)!=2 for x in nbr.values()):continue
                w=[min(nbr)]
                while True:
                    z=min(x for x in nbr[w[-1]] if len(w)<2 or x!=w[-2])
                    if z==w[0]:break
                    w.append(z)
                if len(w)==len(C):
                    mid=set().union(*S)&set().union(*(self.E-S))
                    assert set(w)&self.V==mid and len(w)==2*len(mid)
                    self.cuts[S]=frozenset(C),tuple(w)

    def order(self,S,med,seed):
        w=self.cuts[S][1]
        a=tuple((max(x,y),min(x,y)) for x,y in adj(w)) if med else tuple(v for v in w if v>=0)
        k=(seed+len(S))%len(a)
        a=a[k:]+a[:k]
        return a[::-1] if (seed+len(S))%2 else a

    def geometry(self,S,A,B,med,seed):
        P,L,R=[self.cuts[x][0] for x in (S,A,B)]
        # Walk each of the three interfaces independently between common junctions.
        def path(C):
            d=defaultdict(set)
            for x,y in C:
                d[x].add(y)
                d[y].add(x)
            ends=sorted(x for x in d if len(d[x])==1)
            assert len(ends)==2
            a=[ends[seed%2]]
            while len(a)<=len(C):
                z=d[a[-1]]-set(a)
                assert len(z)==1
                a.append(z.pop())
            return a
        assert P==L^R
        paths=[path(X) for X in (P&L,P&R,L&R)]
        assert len({(a[0],a[-1]) for a in paths})==1
        a=paths[0]
        I,J=[(v,) if v>=0 and not med else () for v in (a[0],a[-1])]
        def inner(a):
            if med:return tuple((max(x,y),min(x,y)) for x,y in zip(a,a[1:]))
            return tuple(x for x in a[1:-1] if x>=0)
        l,r,f=map(inner,paths)
        r=r[::-1]
        return I+l+J+f[::-1], f+J+r+I, I+l+J+r, len(f),len(I),len(J)

    def leaf(self,S,w,med):
        e,=S
        T=Counter()
        if not med:
            T[(0,0),0,0,0]=1
            for s in [-1,1]:T[(s,-s),1,self.W[e],s]=1
        else:
            assert len(w)==4
            # Absent edge follows a common endpoint, present follows a face.
            for take in [0,1]:
                pairs=[(i,j) for i,j in combinations(range(4),2) if w[i][take]==w[j][take]]
                assert len(pairs)==2 and (0,2) not in pairs
                T.update(orient(4,pairs,[0]*4,take,take*self.W[e],0))
        return T

    def oracle(self,S,w):
        T=Counter()
        V=set().union(*S)
        for H in subsets(S):
            d,lab,k,z=direct(V,H,self.W)
            if any(x>2 or (x==1 and v not in w) for v,x in d.items()):continue
            paths=defaultdict(list)
            for i,v in enumerate(w):
                if d[v]==1:paths[lab[v]].append(i)
            loops=k-len(V)+len(d)-len(paths)
            T.update(orient(len(w),list(paths.values()),[d[v] for v in w],len(H),z,loops))
        return T

    def run(self,med,seed,all_splits=False,bug=False,require=None):
        def forced(nodes):
            return {i:require[v] for i,v in enumerate(nodes) if v in require} if require else {}
        stats=Counter()
        @lru_cache(None)
        def solve(S):
            w=self.order(S,med,seed)
            if len(S)==1:T=self.leaf(S,w,med)
            else:
                T=None
                for A,B in splits(S):
                    a,b,p,f,i,j=self.geometry(S,A,B,med,seed)
                    U=reorder(solve(A),self.order(A,med,seed),a)
                    V=reorder(solve(B),self.order(B,med,seed),b)
                    Q=reorder(merge(U,V,f,i,j,bug,forced(b[:f])),p,w)
                    stats[i,j]+=1
                    if not f:stats['empty']+=1
                    if T is not None:assert Q==T
                    T=Q
                    if not all_splits:break
                assert T is not None
            if not med and not bug and not require:
                assert T==self.oracle(S,w),S
                stats['oracle']+=1
            return T
        def splits(S):
            a=[X for X in subsets(S) if X in self.cuts and S-X in self.cuts]
            a.sort(key=lambda X:(abs(len(S)-2*len(X)),len(self.cuts[X][0])+len(self.cuts[S-X][0]),tuple(sorted(X))))
            if a and not all_splits:a=[a[seed%len(a)]]
            for X in a:yield X,S-X
        T=None
        for A,B in splits(self.E):
            w=self.order(A,med,seed)
            Q=merge(solve(A),reorder(solve(B),self.order(B,med,seed),w[::-1]),len(w),0,0,forced=forced(w[::-1]))
            if T is not None:assert T==Q
            T=Q
            stats['roots']+=1
        assert T is not None
        return T,stats

def orient(n,pairs,degs,m,z,loops):
    T=Counter()
    for s in product([-1,1],repeat=len(pairs)):
        word=list(degs)
        for (i,j),a in zip(pairs,s):word[i],word[j]=a,-a
        for k in range(loops+1):
            T[tuple(word),m,z,sum(s)+2*loops-4*k]+=comb(loops,k)
    return T

def examples():
    def ring(n):return list(range(n))
    def wheel(n):return [ring(n)]+[[j,i,n] for i,j in adj(ring(n))]
    def theta(n):return [[0,i,1,2+(i-1)%n] for i in range(2,n+2)]
    def prism(n):return [ring(n),ring(2*n)[n:][::-1]]+[[j,i,i+n,j+n] for i,j in adj(ring(n))]
    yield 'triangle', [ring(3),ring(3)[::-1]]
    yield 'diamond', [[0,1,2],[2,1,3],[0,2,3,1]]
    yield 'cycle6',[ring(6),ring(6)[::-1]]
    yield 'K4',wheel(3)
    yield 'K2,3',theta(3)
    yield 'K2,5',theta(5)
    yield 'wheel6',wheel(5)
    yield 'prism',prism(3)
    yield 'cube',prism(4)
    yield 'octahedron',wheel(4)[1:]+[[i,j,5] for i,j in adj(ring(4))]
    yield 'grid',[[0,1,4,3],[1,2,5,4],[3,4,7,6],[4,5,8,7],[0,3,6,7,8,5,2,1]]

if __name__=='__main__':
    total=Counter()
    for name,faces in examples():
        g=Map(faces)
        cycles,rk=brute(g.V,g.E,g.W)
        stats=Counter()
        for seed in range(4):
            for med in (False,True):
                T,s=g.run(med,seed,len(g.E)<=6)
                stats.update(s)
                if med:
                    got=Counter()
                    for (m,z,h),c in poly(T).items():
                        k=h+len(g.V)-m
                        assert k%2==0
                        got[m,z,k//2]+=c
                    assert got==rk
                else:assert poly(T)==cycles
        total.update(stats)
        print(name,len(g.E),'edges',len(g.cuts),'disk sides',sum(cycles.values()),'collections',sum(rk.values()),'subsets',stats['roots'],'roots')
        if name in ('triangle','diamond','K4'):
            bad=g.run(False,0,bug=True)[0]
            ok=g.run(False,0)[0]
            assert (bad!=ok)==(name!='triangle')
            print('seam mutant',sorted(bad.items()),'correct',sorted(ok.items()))
    print('combined counts',sorted(total.items(),key=lambda x:str(x[0])))
    assert all(total[p] for p in product(range(2),repeat=2)) and total['empty']

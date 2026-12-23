"""Grouped contraction without a meander bound. Integers +1,-1 denote brackets."""
from collections import Counter,defaultdict
from itertools import product
from disks import adj, edge, subsets, direct

def walk(w):
    a=[]
    pairs=[]
    for i,x in enumerate(w):
        if x==1:a.append(i)
        elif x==-1:
            if not a:return None,None
            pairs.append((a.pop(),i))
    return pairs,a

def trace(u,v):
    # Reference by connected components on actual prefix sites, including double links
    if any((abs(i)==1)!=(abs(j)==1) or (abs(i)!=1 and i+j!=2) for i,j in zip(u,v)):return None
    L,A=walk(u)
    R,B=walk(v)
    if A is None or B is None:return None
    labels=list(range(len(u)))
    for x,y in L+R:
        a,b=labels[x],labels[y]
        if a==b:return None
        labels=[a if z==b else z for z in labels]
    ports=defaultdict(list)
    for j,i in enumerate(A):ports[labels[i]].append(j+1)
    for j,i in enumerate(B):ports[labels[i]].append(-j-1)
    return pack(ports.values())

def pack(pairs):
    return tuple(sorted(tuple(sorted(x)) for x in pairs))

def step(P,x,y):
    # Positive labels are left ports, negative labels right ports.
    if abs(x)!=1:return P if x+y==2 else None
    if abs(y)!=1:return None
    Q=dict(list(P)+[(b,a) for a,b in P])
    i=sum(z>0 for z in Q)
    j=len(Q)-i
    if (not i and x<0) or (not j and y<0):return None
    if x<0 and y<0 and Q[i]==-j:return None
    a=i+1 if x>0 else Q[i]
    b=-j-1 if y>0 else Q[-j]
    return pack([(r,s) for r,s in P if (x>0 or i not in (r,s)) and
                 (y>0 or -j not in (r,s))]+[(a,b)])

def stream(table,f):
    D=Counter({(w,(),()):c for w,c in table.items()})
    for k in range(f):
        B=Counter()
        for (w,v,P),c in D.items():
            x=w[0]
            for y in ((1,-1) if abs(x)==1 else (2-x,)):
                R=step(P,x,y)
                if R is not None:B[w[1:],v+(y,),R]+=c
        D=B
    return D

def prefix_test():
    # Distinct synthetic entries ensure that sums over forgotten left prefixes are tested.
    for f in range(7):
        inp={}
        exp=Counter()
        trials=valid=0
        for idx,u in enumerate(product((0,2,1,-1),repeat=f)):
            _,a=walk(u)
            if a is None:continue
            X=(-1,)*len(a)+(0,)*(f-len(a))
            inp[u+X]=idx+1
            for v in product(*[((1,-1) if abs(x)==1 else (2-x,)) for x in u]):
                trials+=1
                P=trace(u,v)
                if P is None:continue
                exp[X,v,P]+=idx+1
                valid+=1
        assert stream(inp,f)==exp
        print('prefix length',f,'candidate pairs',trials,'accepted',valid,'aggregates',len(exp))

def example():
    # Shared 1..4, a=L1, b=L2, c=R1, d=R2.
    a,b,c,d=5,6,7,8
    V=set(range(1,9))
    L={edge(*e) for e in [(1,2),(3,a),(4,b),(2,a),(a,b)]}
    R={edge(*e) for e in [(1,c),(2,d),(3,4),(2,3),(4,d),(c,d)]}
    O={edge(a,c),edge(b,d),edge(a,d)}
    W={e:10 if e in [edge(2,a),edge(a,b),edge(c,d),edge(a,d)] else int(e==edge(2,d)) for e in L|R|O}
    # Form a rotation system by gluing the three disk polygons. Check its faces.
    discs=[([1,2,3,4,b,a],L),([c,d,4,3,2,1],R),([a,b,d,c],O)]
    rot=defaultdict(list)
    for order,E in discs:
        for i,x in enumerate(order):
            rot[x]+=[z for z in order[i+1:]+order[:i] if edge(x,z) in E]
        for x,y in E:
            i,j=sorted((order.index(x),order.index(y)))
            for s,t in E:
                if len({x,y,s,t})==4:assert (s in order[i+1:j])==(t in order[i+1:j])
    rem={(x,y) for x in V for y in rot[x]}
    faces=[]
    while rem:
        x,y=min(rem)
        w=[]
        while (x,y) in rem:
            rem.remove((x,y))
            w.append(x)
            x,y=y,rot[y][rot[y].index(x)-1]
        assert x==w[0] and len(w)==len(set(w))
        faces.append(w)
    assert len(faces)==len(W)-len(V)+2
    print('faces',faces)
    # Check medial connectivity of all six sides, retaining both corners at degree two.
    for E in [L,R,O,L|R,R|O,O|L]:
        seen={min(E)}
        while True:
            old=len(seen)
            for x in V:
                for y,z in adj(rot[x]):
                    u,v=edge(x,y),edge(x,z)
                    if u in seen and v in E:seen.add(v)
            if len(seen)==old:break
        if E!=seen:
            # Medial edges are undirected.
            while True:
                old=len(seen)
                for x in V:
                    for y,z in adj(rot[x]):
                        u,v=edge(x,y),edge(x,z)
                        if u in E and v in E and ({u,v}&seen):seen|={u,v}
                if len(seen)==old:break
        assert E==seen
    def table(E,order):
        T=Counter()
        for S in subsets(E):
            deg,lab,k,w=direct(V,S,W)
            if any(j>2 for j in deg.values()) or k+len(S)!=len(V):continue
            word=[]
            seen=set()
            for x in order:
                if deg[x]!=1:word.append(deg[x])
                else:
                    word.append(-1 if lab[x] in seen else 1)
                    seen.add(lab[x])
            assert walk(word)[1]==[]
            T[tuple(word),w]+=1
        return T
    A=table(L,[1,2,3,4,b,a])
    B=table(R,[1,2,3,4,d,c])
    U=defaultdict(Counter)
    for (s,w),n in A.items():U[w][s]=n
    G=Counter()
    for w,T in U.items():
        for (X,v,P),m in stream(T,4).items():
            for (s,y),n in B.items():
                if s[:4]==v and len(walk(v)[1])==sum(i<0 for pair in P for i in pair):
                    if len(walk(s)[1])==0:
                        G[X,s[4:],P,w+y]+=m*n
    # Reconstruct suffix paths from ports. All exposed suffixes on this fixture have length 2.
    hist=Counter()
    for (X,Y,P,w),m in G.items():
        Q=[]
        D={}
        for word,side,outer in [(X,1,[b,a]),(Y,-1,[d,c])]:
            stack=[side*i for i in range(1,1+sum(side*x>0 for pair in P for x in pair))]
            for v,s in zip(outer,word):
                if s==1:stack.append(('new',v))
                if s==-1:
                    x=stack.pop()
                    if isinstance(x,tuple):Q.append(edge(x[1],v))
                    else:D[x]=v
            assert not stack
        Q+=[edge(D[i],D[j]) for i,j in P]
        for S in subsets(O):
            if edge(a,c) not in S:continue
            deg,_,_,z=direct(V,S,W)
            if any(deg[x]+abs(s)!=2 for x,s in zip([b,a,d,c],X+Y)):continue
            # Trace multigraph without deduplicating a parallel connection.
            rel={i:i for i in (a,b,c,d)}
            loops=0
            for x,y in Q+list(S):
                l,r=rel[x],rel[y]
                loops+=l==r
                rel={i:(l if j==r else j) for i,j in rel.items()}
            if loops==1:hist[w+z]+=m
    ans=Counter()
    byedge=Counter()
    for H in subsets(set(W)):
        deg,_,k,w=direct(V,H,W)
        if k==1 and all(deg[x]==2 for x in V):
            ans[w]+=1
            for e in H:byedge[e,w]+=1
    assert hist==Counter({w:n for (e,w),n in byedge.items() if e==edge(a,c)})=={1:1,10:2}
    assert all(sum(byedge[e,w] for e in W)==len(V)*n for w,n in ans.items())
    print('all tours',sorted(ans.items()),'reserved',sorted(hist.items()))
    print('equal suffixes',sorted((P,w,n) for (X,Y,P,w),n in G.items() if X==Y==(-1,-1)))
    assert trace((1,-1,1,1),(1,1,1,-1))==((-2,-1),(1,2))
    assert trace((1,-1,1,1),(1,1,-1,1))==((-2,2),(-1,1))

if __name__=='__main__':
    prefix_test()
    example()

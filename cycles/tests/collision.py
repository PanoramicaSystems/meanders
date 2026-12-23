"""Two input weightings with identical entire outer distance products."""
from itertools import product
from functools import cache
from collections import Counter,defaultdict
from disks import direct,subsets,adj,edge
from bracket import trace
a,b,c,d,h,A,B,C,D=range(5,14)
V=set(range(1,14))
L=frozenset([(1,2),(3,a),(4,h),(b,h),(2,a),(a,b)])
R=frozenset([(1,c),(2,d),(3,4),(2,3),(4,d),(c,d)])
O=frozenset([(a,A),(b,B),(c,C),(d,D),(A,B),(B,D),(C,D),(A,C)])
E=L|R|O
faces=[[1,2,a,A,C,c],[1,c,d,2],[c,C,D,d],[2,3,a],[2,d,4,3],[3,4,h,b,a],[4,d,D,B,b,h],[a,b,B,A],[A,B,D,C]]
darts=[e for w in faces for e in adj(w)]
assert len(faces)+len(V)==len(E)+2
assert Counter(darts)==Counter(e for x,y in E for e in [(x,y),(y,x)])
# Each vertex link must be a single cycle in the oriented face system.
for x in V:
    nxt={w[i-1]:w[(i+1)%len(w)] for w in faces for i,y in enumerate(w) if y==x}
    y=min(nxt)
    seen=set()
    while y not in seen:
        seen.add(y)
        y=nxt[y]
    assert y==min(nxt) and seen==set(nxt)==set(nxt.values())
corners={(v,-j):{edge(v,w[i-1]),edge(v,w[(i+1)%len(w)])} for j,w in enumerate(faces,1) for i,v in enumerate(w)}
@cache
def radial(S):
    adjc=defaultdict(set)
    for (x,y),pair in corners.items():
        if len(pair&S)==1:
            adjc[x].add(y)
            adjc[y].add(x)
    if not adjc or any(len(t)!=2 for t in adjc.values()):return ()
    path=[min(adjc)]
    while True:
        z=adjc[path[-1]]-set(path)
        if not z:break
        path.append(min(z))
    if len(path)!=len(adjc):return ()
    return tuple(x for x in path if x>0)
@cache
def tree(S):
    if not 0<len(radial(S))<=6:return None
    if len(S)==1:return next(iter(S))
    for X in subsets(S):
        if not X or X==S or min(S) not in X:continue
        T=tree(X)
        if T and (U:=tree(S-X)):return (T,U)

def word(S,nodes,W):
    deg,lab,k,z=direct(V,S,W)
    if k+len(S)!=len(V) or any(x>2 for x in deg.values()):return None
    if any(deg[x]!=2 for x in set().union(*S)-set(nodes)):return None
    seen=set()
    w=[]
    for v in nodes:
        if deg[v]!=1:w.append(deg[v])
        else:
            w.append(-1 if lab[v] in seen else 1)
            seen.add(lab[v])
    return tuple(w)
def small(D,k,x):
    if k not in D or x<D[k]:D[k]=x

def products(price):
    W={e:(price if e==(2,d) else 10 if e in [(2,a),(a,b),(c,d),(A,B),(C,D)] else 0) for e in E}
    def cost(S):return sum(W[x] for x in S)
    def child(S,order):
        T={}
        for X in subsets(S):
            if S==L and not {(4,h),(b,h)}<=X:continue
            w=word(X,order,W)
            if w is not None:small(T,w,cost(X))
        return T
    U=child(L,[1,2,3,4,b,a])
    Z=child(R,[1,2,3,4,d,c])
    raw={}
    filtered={}
    for x,y in product(U,Z):
        if any(abs(i)+abs(j)!=2 for i,j in zip(x[:4],y[:4])):continue
        small(raw,(x[4:],y[4:]),U[x]+Z[y])
        if trace(x[:4],y[:4]) is not None:small(filtered,(x[4:],y[4:]),U[x]+Z[y])
    parent={}
    exact={}
    tours=Counter()
    for S in subsets(L|R):
        if not {(4,h),(b,h)}<=S:continue
        deg,lab,k,z=direct(V,S,W)
        if not all(deg[v]==2 for v in range(1,5)):continue
        w=word(S,[a,b,d,c],W)
        if w is None:continue
        small(parent,w,z)
        x=word(S&L,[1,2,3,4,b,a],W)
        y=word(S&R,[1,2,3,4,d,c],W)
        small(exact,(x[4:],y[4:]),z)
        for T in subsets(O):
            dv,_,count,weight=direct(V,S|T,W)
            if count==1 and all(dv[v]==2 for v in V):tours[weight]+=1
    assert filtered==exact
    print('price',price,'parent',sorted(parent.items()),'tours',sorted(tours.items()))
    assert min(tours)==price
    return raw,filtered,parent
if __name__=='__main__':
    cert=[((1,2),((2,a),((3,a),((4,h),((a,b),(b,h)))))),
          ((1,c),((2,3),(((2,d),(c,d)),((3,4),(4,d))))),
          ((a,A),((b,B),((c,C),((d,D),((A,B),((A,C),((B,D),(C,D))))))))]
    def test_tree(T):
        if isinstance(T[0],int):S=frozenset([T])
        else:
            X,Y=map(test_tree,T)
            assert not X&Y
            S=X|Y
        assert 0<len(radial(S))<=6
        return S
    assert list(map(test_tree,cert))==[L,R,O]
    for S in [L,R,O]:
        print('cut',radial(S),'tree',tree(S))
        assert tree(S)
    r1,f1,p1=products(1)
    r2,f2,p2=products(2)
    assert r1==r2 and f1==f2 and p1!=p2
    assert (len(r1),len(f1))==(10,9)
    key=(1,-1,1,-1)
    assert p1[key]==1 and p2[key]==2 and p1.keys()==p2.keys()
    assert all(p1[w]==p2[w] for w in p1 if w!=key)
    print('same finite minima',len(r1),len(f1),'changed parent keys',[w for w in p1 if p1[w]!=p2[w]])
    # Replace a--A by the zero-weight grid path as in the proof.
    def grid(i,j):
        return {(0,0):a,(0,1):A}.get((i,j),20+8*i+j)
    snake=[grid(0,j) for j in range(8)]
    for i in range(1,8):
        snake.extend(grid(i,j) for j in (range(7,0,-1) if i%2 else range(1,8)))
    snake.extend(grid(i,0) for i in range(7,0,-1))
    assert len(set(snake))==64 and set(snake)&V=={a,A}
    edges={edge(grid(i,j),grid(i+di,j+dj)) for i in range(8) for j in range(8)
           for di,dj in [(1,0),(0,1)] if i+di<8 and j+dj<8}
    snake_edges={edge(x,y) for x,y in adj(snake)}
    assert snake_edges<=edges and edges&E=={(a,A)}
    for cross in (0,1):
        for expensive in (0,1):
            base={(1,2),(3,a),(4,h),(b,h),(1,c)}
            inside={(2,3),(4,d)} if cross else {(2,d),(3,4)}
            outside={(b,B),(c,C),(d,D)}|({(A,B),(C,D)} if expensive else {(A,C),(B,D)})
            tour=base|inside|outside|(snake_edges-{(a,A)})
            vertices=V|set(snake)
            deg,_,k,_=direct(vertices,tour,{x:0 for x in tour})
            assert len(vertices)==75 and all(deg[x]==2 for x in vertices) and k==1+(cross!=expensive)
            print('grid 75 vertices, cross',cross,'expensive exterior',expensive,'cycles',k)

"""Certificates for the join in Appendix A. Check the small piece and an 8 by 8 grid path.
No assumption about which optimal decomposition a solver would select."""
from disks import Map,adj,edge,subsets,direct
from functools import cache

faces=[[1,2,5,7],[1,7,8,2],[2,3,5],[2,8,4,3],[3,4,6,5],[4,8,6],[5,6,8],[5,8,7]]
g=Map(faces)
a,b,c,d=5,6,7,8
L=((1,2),((2,a),((3,a),((4,b),(a,b)))))
R=((1,c),((2,3),(((2,d),(c,d)),((3,4),(4,d)))))
O=((a,c),((a,d),(b,d)))
def check(T):
    if isinstance(T[0],int):S=frozenset([T])
    else:
        U,V=map(check,T)
        assert not U&V
        S=U|V
    assert S in g.cuts and len(g.cuts[S][0])<=12
    return S
X,Y,Z=map(check,(L,R,O))
assert len(X)+len(Y)+len(Z)==len(g.E) and X|Y|Z==g.E
assert g.geometry(X|Y,X,Y,False,0)[3:]==(4,0,0)
print('three cuts',*(len(g.cuts[t][0])//2 for t in (X,Y,Z)))
def width(T):
    if isinstance(T[0],int):return frozenset([T]),2
    assert len(T)==2
    U,i=width(T[0])
    V,j=width(T[1])
    assert not U&V
    return U|V,max(i,j,len(g.cuts[U|V][0])//2)
# Search independently with a threshold, one cut per subproblem.
@cache
def feasible(S,k):
    if S not in g.cuts or len(g.cuts[S][0])>2*k:return False
    if len(S)==1:return next(iter(S))
    for U in subsets(S):
        if not U or U==S or min(S) not in U:continue
        x=feasible(U,k)
        if x:
            y=feasible(S-U,k)
            if y:return (x,y)
    return False
S=g.E-{(1,2)}
assert not feasible(S,2)
assert width(feasible(S,3))==(S,3)
print('small piece optimum 3')
u=8
def point(i,j):
    return {(0,0):a,(0,1):c}.get((i,j),9+i*u+j)
walk=[point(0,j) for j in range(u)]
for i in range(1,u):
    walk.extend(point(i,j) for j in (range(u-1,0,-1) if i%2 else range(1,u)))
walk.extend(point(i,0) for i in range(u-1,0,-1))
grid={edge(point(i,j),point(i+di,j+dj)) for i in range(u) for j in range(u)
      for di,dj in [(0,1),(1,0)] if i+di<u and j+dj<u}
tour={edge(i,j) for i,j in adj(walk)}
assert len(set(walk))==u*u and tour<=grid and grid&g.E=={(a,c)} and (a,c) in tour
V=set(walk)|g.V
for price in [0,1]:
    old={(1,2),(3,a),(4,b),(1,c),(b,d)}|({(2,d),(3,4)} if price else {(2,3),(4,d)})
    H=old|(tour-{(a,c)})
    deg,_,k,_=direct(V,H,{e:0 for e in H})
    assert set(deg)==V and set(deg.values())=={2} and k==2-price
    print('grid splice vertices',len(V),'price',price,'circuits',k)

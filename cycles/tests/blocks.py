"""Degree filters and articulation messages against raw subsets.
Check expanded Tutte coefficients against independent deletion/contraction."""
from collections import Counter
from itertools import product
from math import comb
from disks import Map,brute,poly,examples,edge

ONE=Counter({(0,0,0):1})
def mul(A,B):
    C=Counter()
    for a,x in A.items():
        for b,y in B.items():
            C[tuple(i+j for i,j in zip(a,b))]+=x*y
    return C

def tutte(rk,N,kE):
    T=Counter()
    for (m,z,k),c in rk.items():
        a,b=k-kE,m-N+k
        assert a>=0 and b>=0
        for i,j in product(range(a+1),range(b+1)):
            T[i,j]+=c*comb(a,i)*comb(b,j)*(-1)**(a+b-i-j)
    assert min(T.values())>=0
    return +T

def delete_contract(E):
    if not E:return Counter({(0,0):1})
    (a,b),*R=E
    if a==b:return mul({(0,1):1},delete_contract(R))
    C=[(a if u==b else u,a if v==b else v) for u,v in R]
    part=delete_contract(C)
    seen={a}
    for _ in R:
        for e in R:
            if set(e)&seen:seen.update(e)
    if b not in seen:return mul({(1,0):1},part)
    return part+delete_contract(R)

def tri(a,b,c):return Map([[a,b,c],[c,b,a]])

def block(g,parent=None,children=None):
    children=children or {}
    msg={}
    for v,ls in children.items():
        unused,used=ONE,Counter()
        for A,B in ls:
            unused,used=mul(unused,A),mul(used,A)+mul(unused,B)
        msg[v]={0:unused+used,2:unused}
    out=[]
    for val in ([0,2] if parent is not None else [0]):
        ans=Counter()
        for word in product([0,2],repeat=len(msg)):
            d=dict(zip(msg,word))
            if parent is not None:d[parent]=val
            x=poly(g.run(False,1,require=d)[0])
            for v in msg:x=mul(x,msg[v][d[v]])
            ans+=x
        out.append(ans)
    return out if parent is not None else out[0]

def check_tutte(g):
    M=poly(g.run(True,1)[0])
    n=len(g.V)
    rk=Counter({(m,z,(h+n-m)//2):c for (m,z,h),c in M.items()})
    T=tutte(rk,n,1)
    assert T==delete_contract(sorted(g.E))
    return T

if __name__=='__main__':
    for name,faces in examples():
        g=Map(faces)
        T=check_tutte(g)
        print(name,'Tutte terms',len(T),'trees',sum(T.values()))
        H=poly(g.run(False,2,require={v:2 for v in g.V})[0])
        assert H==Counter({k:c for k,c in brute(g.V,g.E,g.W)[0].items() if k[0]==len(g.V)})
    A=tri(0,1,2)
    B=tri(0,3,4)
    C=tri(0,5,6)
    D=tri(3,7,8)
    F=tri(9,10,11)
    # Bridge 1--9 and a separate edge 12--13. Vertex 14 is isolated.
    W={(1,9):0,(12,13):2}
    T=Counter({(2,0):1})
    for g in (A,B,C,D,F):
        W.update(g.W)
        T=mul(T,check_tutte(g))
    got=block(A,children={0:[block(B,0,{3:[block(D,3)]}),block(C,0)]})
    got=mul(got,block(F))
    cycles,rk=brute(set(range(15)),set(W),W)
    assert got==cycles
    assert T==tutte(rk,15,3)==delete_contract(sorted(W))
    print('multi-block',len(W),'edges',sum(cycles.values()),'collections',len(T),'Tutte terms')
    for n in (0,1,4):
        assert brute(set(range(n)),set(),{})==(ONE,{(0,0,n):1})

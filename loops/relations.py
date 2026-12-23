"""Finite rank and common-arch tests with independent exact checks."""
from paths import chart,components,dyck,edges
from fractions import Fraction as F
from itertools import product

def rank(rows):
    rows=[list(map(F,r)) for r in rows]
    i=0
    for j in range(len(rows[0])):
        p=next((u for u in range(i,len(rows)) if rows[u][j]),None)
        if p is None:continue
        rows[p],rows[i]=rows[i],rows[p]
        for a in range(i+1,len(rows)):
            c=rows[a][j]/rows[i][j]
            if c:rows[a]=[x-c*y for x,y in zip(rows[a],rows[i])]
        i+=1
    return i

def check(n):
    marks=set()
    for x,y in product(dyck(n),repeat=2):
        A,B=chart(x),chart(y)
        loops=list(components(A,B))
        total=len(loops)
        D=sum(len(C)==2 for C in loops)
        short=sum(max(C)-min(C)==1 for C in loops)
        long=D-short
        fourA=sum(len(C)==4 and max(C)-min(C)==3 and A[min(C)]==min(C)+1 for C in loops)
        fourB=sum(len(C)==4 and max(C)-min(C)==3 and B[min(C)]==min(C)+1 for C in loops)
        support4=sum(len(C)==4 for C in loops)
        marks.add((total,D,short,fourA,fourB,support4,long,fourA+fourB))
    base=min(marks)
    m=[[x-y for x,y in zip(row,base)] for row in marks]
    r=rank([row[:6] for row in m])
    print(n,len(marks),r,rank(m))
    assert r==rank(m)
    if n>=5:assert r==6

def gap0(n):
    # Detect the first test plan's order/site ambiguity by comparing with
    # the actual numbers of pairs of marked arches.
    C=[len(dyck(i))**2 for i in range(n+1)]
    wrong=sum((n-i)*C[i]*C[n-i-1] for i in range(n))
    true=sum((2*(n-i)-1)*C[i]*C[n-i-1] for i in range(n))
    S=T=0
    for i in range(n-1):
        for j in range(n-i-1):
            k=n-i-j-2
            S+=(k+2)*(k+1)//2*C[i]*C[j]*C[k]
            T+=(j+1)*(k+1)*C[i]*C[j]*C[k]
    print(n,wrong,true,S,T)
if __name__=='__main__':
    print('order, distinct rows, affine rank on six columns, rank with two redundant columns')
    for n in range(1,7):check(n)
    print('negative control: n, wrong single, true single, wrong separated and wrong nested')
    for n in range(1,5):gap0(n)

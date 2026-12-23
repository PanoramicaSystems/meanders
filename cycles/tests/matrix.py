"""Exact integer checks of index alignment, Kronecker factors and rectangular blocking.
Test a scaled rational identity on 2x2 blocks (Strassen), not a record scheme."""
from itertools import product
from random import Random
from collections import Counter
rng=Random(37531)
stats=Counter()

def random_matrix(a,b):
    return [[rng.randrange(-100,101) for _ in range(b)] for _ in range(a)]

def block(A,i,j,s):
    return [row[j:j+s] for row in A[i:i+s]]

def lin(*terms):
    return [[sum(c*A[i][j] for c,A in terms) for j in range(len(terms[0][1][0]))]
            for i in range(len(terms[0][1]))]

def square(A,B):
    n=len(A)
    if n==1:
        stats['scalars']+=1
        return [[A[0][0]*B[0][0]]]
    h=n//2
    a,b,c,d=[block(A,i,j,h) for i,j in product((0,h),repeat=2)]
    e,f,g,k=[block(B,i,j,h) for i,j in product((0,h),repeat=2)]
    def term(x,y):
        return square(lin((2,x)),lin((3,y)))
    p=term(lin((1,a),(1,d)),lin((1,e),(1,k)))
    q=term(lin((1,c),(1,d)),e)
    r=term(a,lin((1,f),(-1,k)))
    s=term(d,lin((1,g),(-1,e)))
    t=term(lin((1,a),(1,b)),k)
    u=term(lin((1,c),(-1,a)),lin((1,e),(1,f)))
    v=term(lin((1,b),(-1,d)),lin((1,g),(1,k)))
    tl=lin((5,p),(5,s),(-5,t),(5,v))
    tr=lin((5,r),(5,t))
    bl=lin((5,q),(5,s))
    br=lin((5,p),(-5,q),(5,r),(5,u))
    C=[x+y for x,y in zip(tl+bl,tr+br)]
    assert all(z%30==0 for row in C for z in row)
    stats['exact divisions']+=n*n
    return [[z//30 for z in row] for row in C]

def rect(A,B):
    m,n,k=len(A),len(B),len(B[0])
    h=min(m,n,k)
    C=[[0]*k for _ in range(m)]
    for i,j,l in product(range(0,m,h),range(0,k,h),range(0,n,h)):
        D=square(block(A,i,l,h),block(B,l,j,h))
        for p in range(h):
            for q in range(h):C[i+p][j+q]+=D[p][q]
    return C

def kron(row,K,f):
    d=len(K)
    for i in range(f):
        scale=d**i
        row=[sum(row[j+(a-(j//scale)%d)*scale]*K[a][(j//scale)%d] for a in range(d))
             for j in range(d**f)]
    return row

def test(d,l,f,r,t):
    # Multiply K by t once at each position to stay over integers.
    K=[[t,t,0,0],[t,0,0,0],[0,0,0,t*t],[0,0,1,0]]
    if d==2:K=[x[2:] for x in K[2:]]
    m,n,k=d**l,d**f,d**r
    A=random_matrix(m,n)
    B=random_matrix(n,k)
    w=list(product(range(d),repeat=f))
    C=rect([kron(row,K,f) for row in A],[B[w.index(x[::-1])] for x in w])
    # Reference leaves the right indices in the opposite traversal order.
    R=[[0]*k for _ in range(m)]
    for u,x in enumerate(w):
        for v,y in enumerate(w):
            fac=1
            for a,b in zip(x,reversed(y)):fac*=K[a][b]
            if fac:
                for i,j in product(range(m),range(k)):R[i][j]+=fac*A[i][u]*B[v][j]
    assert C==R
    stats['interfaces']+=1

if __name__=='__main__':
    for d,t in product((2,4),(-3,2)):
        for l,f,r in product(range(4 if d==2 else 3),repeat=3):test(d,l,f,r,t)
    for m,n,k in [(1,7,17),(3,5,6),(7,5,3),(13,3,8),(9,9,9)]:
        A=random_matrix(m,n)
        B=random_matrix(n,k)
        def pad(M):
            a,b=len(M),len(M[0])
            c,e=1<<(a-1).bit_length(),1<<(b-1).bit_length()
            return [row+[0]*(e-b) for row in M]+[[0]*e for _ in range(c-a)]
        C=rect(pad(A),pad(B))
        assert [row[:k] for row in C[:m]]==[[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
        stats['padded products']+=1
    print(sorted(stats.items()))

"""Run with ordinary Python 3.10+ (without -O). No input files or dependencies."""
import itertools as it
from math import comb, factorial
import sys

def arches(n):
    for plus in it.combinations(range(2*n),n):
        s=set(plus)
        stack=[]
        edges=set()
        for i in range(2*n):
            if i in s:
                stack.append(i)
            elif stack:
                edges.add((stack.pop(),i))
            else:
                break
        else:
            yield frozenset(edges)

def check(n):
    a=[(comb(2*i,i)//(i+1))**2 for i in range(n+1)]
    tables=list(arches(n))
    assert len(set(tables))**2==a[n]
    hist=[0]*(n+1)
    nest=apart=0
    for i,x in enumerate(tables):
        for j in range(i+1):
            w=1+(j<i)
            common=x & tables[j]
            hist[len(common)]+=w
            for (u,v),(b,c) in it.combinations(common,2):
                if v<b or c<u:
                    apart+=w
                else:
                    assert u<b<c<v or b<u<v<c
                    nest+=w
    assert sum(hist)==a[n]
    assert sum(i*q for i,q in enumerate(hist))==sum((2*(n-i)-1)*a[i]*a[n-i-1] for i in range(n))
    A=B=0
    for i in range(n-1):
        for j in range(n-1-i):
            k=n-2-i-j
            wt=a[i]*a[j]*a[k]
            A+=comb(2*k+2,2)*wt
            B+=(2*j+1)*(2*k+1)*wt
    assert (apart,nest)==(A,B)
    if n>=2:
        assert A and B and A<sum(comb(i,2)*q for i,q in enumerate(hist))
    p=[1]+[0]*n
    for r in range(n+1):
        p=[sum(p[j]*a[i-j] for j in range(i+1)) for i in range(n+1)]
        assert (r+1)*sum(comb(i,r)*q for i,q in enumerate(hist))==comb(2*n,r)*p[n-r]
    print(n,sum(hist),apart,nest,hist)

if __name__=='__main__':
    print('n ordered-pairs separated nested histogram')
    for n in range(1,1+int(sys.argv[1] if len(sys.argv)>1 else 8)):
        check(n)

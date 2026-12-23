"""Cap and dihedral rules on all Dyck diagrams up to 12 sites, plus a crossing."""
from collections import Counter
from transform import words
from bracket import walk
from disks import orient,reorder,merge

def spins(n,P):
    return orient(n,P,[0]*n,0,0,0)

def cap(n,P,i):
    D=Counter()
    for (s,m,z,h),c in spins(n,P).items():
        if s[i]!=s[i+1]:D[s[:i]+s[i+2:],m,z,h+s[i]]+=c
    mate={x:y for a,b in P for x,y in [(a,b),(b,a)]}
    a,b=mate[i],mate[i+1]
    Q=[(x,y) for x,y in P if not {i,i+1}&{x,y}]
    if a!=i+1:Q.append(tuple(sorted((a,b))))
    Q=[(x-2*(x>i),y-2*(y>i)) for x,y in Q]
    return D,orient(n-2,Q,[0]*(n-2),0,0,int(a==i+1))

if __name__=='__main__':
    cases=loops=changes=0
    for n in range(2,13,2):
        sites=tuple(range(n))
        for w in words(n):
            P=walk(w)[0]
            table=spins(n,P)
            for i in range(n-1):
                a,b=cap(n,P,i)
                assert a==b
                cases+=1
                loops+=int((i,i+1) in P)
            for i in range(n):
                shifted=sites[i:]+sites[:i]
                for order in (shifted,shifted[::-1]):
                    R=[tuple(sorted((order.index(a),order.index(b)))) for a,b in P]
                    assert reorder(table,sites,order)==spins(n,R)
                    changes+=1
    print(cases,'caps including',loops,'same strand closures and',changes,'order comparisons')
    A,B=cap(4,[(0,2),(1,3)],0)
    assert A!=B
    print('crossing fails as expected',sorted(A.items()),sorted(B.items()))
    # Two fully glued disks: compare sign contraction with components of two involutions.
    for n in range(2,11,2):
        W=[walk(w)[0] for w in words(n)]
        hist=Counter()
        for P in W:
            for Q in W:
                lab=list(range(n))
                for x,y in P+Q:
                    a,b=lab[x],lab[y]
                    lab=[a if j==b else j for j in lab]
                h=len(set(lab))
                hist[h]+=1
                R=[(n-1-y,n-1-x) for x,y in Q]
                assert merge(spins(n,P),spins(n,R),n,0,0)==orient(0,[],[],0,0,h)
        print('Gram order',n//2,sorted(hist.items()))

"""End-to-end comparisons. Run with assertions (no -O)."""
import sys
from collections import Counter
from itertools import combinations
from math import comb
import bands
import oracle

def compare(full):
    assert __debug__
    for n in range(1,10):
        end = oracle.foldings(n)
        if n == 1:
            assert end == Counter({(0,0):1})
            print('one stamp',sum(end.values()))
            continue
        row = tuple(end[0,d] for d in range(1,n))
        for a,b in combinations(range(n),2):
            assert end[a,b] == row[b-a-1] == row[n-(b-a)-1]
        assert sum(end.values())*2 == n*sum(row)
        print('permutations',n,row,'total',sum(end.values()))
        if n > (6 if full else 4):
            continue
        z,m,stats = oracle.maps(n,True,True)
        print('strip maps',n,dict(stats))
        for mode,expected in (('strip',z),('ends',m)):
            for h in ([1,2,4] if n<=4 else [2]):
                actual = bands.count(n,mode,h)
                assert actual==expected,(mode,h,n,actual-expected,expected-actual)
                assert bands.summary(n,mode,actual)==(sum(end.values()) if mode=='strip'
                                                      else (row,sum(end.values())))
                print('PASS',mode,n,'H',h,'entire polynomial',sorted(actual.items()),flush=True)
    for n in range(1,7):
        row = oracle.closed(n)
        print('matching pairs',n,row)
        if n > (4 if full else 3):
            continue
        z = None
        if n<=3:
            z,_,stats = oracle.maps(2*n,False,True)
            print('closed maps',2*n,dict(stats))
        for h in ([1,2,4] if n<=2 else ([2,4] if n==3 else [4])):
            actual = bands.count(2*n,'closed',h)
            if z is not None:
                assert actual==z,(n,h,actual-z,z-actual)
            assert all(actual[i,j,d]==actual[j,i,d] for i,j,d in actual)
            assert bands.summary(2*n,'closed',actual)==row
            print('PASS closed',2*n,'H',h,'entire polynomial' if z else 'row and symmetry',
                  sorted(actual.items()),flush=True)
    print('ALL COMPARISONS PASSED')

if __name__=='__main__':
    compare('--full' in sys.argv)

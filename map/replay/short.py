"""Replacement counts independently from two perfect matchings and strip orders."""
from functools import cache
from itertools import permutations
from blocks import fold


@cache
def perfect(n):
    if n==0: return ((),)
    return tuple((j,)+tuple(1+x for x in a)+(0,)+tuple(j+1+x for x in b)
                 for j in range(1,n,2)
                 for a in perfect(j-1) for b in perfect(n-j-1))

def by_circuit(m):
    n=2*m+2
    count=0
    # First move from site zero to one on bank 1, then bank 0.
    for b in perfect(n-2):
        bank=(1,0)+tuple(2+x for x in b)
        for a in perfect(n):
            v=1
            for t in range(n-1):
                v=(a,bank)[t%2][v]
                if v==0: break
            if t==n-2: count+=1
    return count

if __name__=='__main__':
    assert __debug__
    for m in range(8):
        n=2*m+1
        b=by_circuit(m)
        if n<=9:
            a=sum(fold([(0,)+p+(n,)]) for p in permutations(range(1,n)))
            assert b==a
        print('m',m,'b',b,'permutation verification',n<=9)
    assert fold([(0,2,1)]) and not fold([(0,2,1,3)])
    assert 1406**5>2**52
    assert (68+38*15)*50<32768
    print('failed exposure control and width cutoff passed')

"""Checks independent of profile enumeration, including nonplanar rotations."""
from collections import Counter
from itertools import product, combinations_with_replacement
from math import comb
from oracle import pairings, components, tour_test
from bands import diff_vector, won

def arbitrary():
    summary = Counter()
    for ds in ((4,4),(3,3,4),(4,4,4),(4,4,3,3),(2,4,4,4),(2,2,3,3,4)):
        rot = [tuple(range(4*i,4*i+d)) for i,d in enumerate(ds)]
        darts = sum(rot,())
        stats = Counter()
        for pairs in pairings(darts):
            stats['candidates'] += 1
            if components(len(ds),((x//4,y//4) for x,y in pairs))!=1:
                continue
            rev = {x:y for x,y in pairs}
            rev.update({y:x for x,y in pairs})
            tour_test(len(ds),rot,rev,stats,planar=False)
        print('rotation',ds,dict(stats))
        summary.update(stats)
    print('rotation totals',dict(summary))
    assert tuple(summary[k] for k in ('candidates','labelled_maps','trees'))==(416850,360708,1084092)

def signs(n):
    banks = tuple(pairings(tuple(range(2*n)),True))
    assignments = 0
    for P,Q in product(banks,repeat=2):
        k = components(2*n,P+Q)
        weights = Counter()
        for choices in product((-1,1),repeat=n):
            s = [0]*(2*n)
            for (a,b),c in zip(P,choices):
                s[a],s[b] = c,-c
            if all(s[a]!=s[b] for a,b in Q):
                weights[sum(choices)+sum(s[a] for a,b in Q)] += 1
                assignments += 1
        assert weights==Counter({4*i-2*k:comb(k,i) for i in range(k+1)})
    print('signs order',n,'pairs',len(banks)**2,'compatible',assignments)
    if n==1:
        assert Counter({0:2}) != weights  # negating Q gives constant 2

def tournament():
    total = 0
    for h in (1,2,4,8,16):
        vectors = [[diff_vector(h,r,x) for x in range(h)] for r in range(h)]
        for n in range(1, 9 if h<=8 else 6):
            for xs in combinations_with_replacement(range(h),n):
                freq = [xs.count(j) for j in range(h)]
                f = freq
                a = 0
                while len(f)>1:
                    m = len(f)//2
                    if sum(f[:m])<=sum(f[m:]):
                        f = f[:m]
                    else:
                        a += m
                        f = f[m:]
                winners = [r for r,row in enumerate(vectors)
                           if won(r,[sum(c) for c in zip(*(row[x] for x in xs))])]
                assert winners==[a] and f[0]<=n//h
                total += 1
    print('histograms',total)

if __name__=='__main__':
    for n in range(7):
        signs(n)
    tournament()
    arbitrary()

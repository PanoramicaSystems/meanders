"""Adversarial profile collisions. Generate GLOBAL event strings directly.
( and ) enter and exit, [] are ordinary pairs local to their current level,
<> are marked pairs between adjacent levels. The optional reverse direction
is used only to check the original, unconstrained-tree gluing criterion.
"""
from collections import Counter
import bands

def enumerate_words(limit,both=False):
    w = []
    opened = [[] for _ in range(limit+1)]
    marked = []
    pairs = []
    def rec(remaining,required,z):
        if required == 0:
            yield ''.join(w),tuple(pairs)
        if remaining==0:
            return
        if remaining>=required+2:
            w.append('(')
            yield from rec(remaining-1,required+1,z+1)
            w[-1]='['
            opened[z].append(len(w)-1)
            yield from rec(remaining-1,required+1,z)
            opened[z].pop()
            if z or both:
                w[-1]='<'
                marked.append((z,len(w)-1))
                yield from rec(remaining-1,required+1,z)
                marked.pop()
            w.pop()
        if z:
            w.append(')')
            yield from rec(remaining-1,required-1,z-1)
            w.pop()
        if opened[z]:
            x = opened[z].pop()
            pairs.append((x,len(w)))
            w.append(']')
            yield from rec(remaining-1,required-1,z)
            w.pop()
            pairs.pop()
            opened[z].append(x)
        if marked and (marked[-1][0] == z+1 or (both and marked[-1][0] == z-1)):
            b,x = marked.pop()
            pairs.append((x,len(w)))
            w.append('>')
            yield from rec(remaining-1,required-1,z)
            w.pop()
            pairs.pop()
            marked.append((b,x))
    yield from rec(limit,0,0)

def project(w,pairs):
    # Use actual mates and depth of each event, not the tested decoder.
    level = []
    z = 0
    for c in w:
        z += c=='('
        level.append(z)
        z -= c==')'
    words = [[] for _ in range(max(level,default=0)+1)]
    links = [[] for _ in words]
    partner = dict(pairs)
    partner.update((b,a) for a,b in pairs)
    gaps = {}
    stack = []
    valid = True
    for i,c in enumerate(w):
        b = level[i]
        if c=='(':
            words[b-1].append(('D',1))
            words[b].append(('I',-1))
        elif c==')':
            words[b].append(('O',0))
        else:
            j = partner[i]
            if j>i:
                stack.append(j)
            elif stack.pop()!=i:
                valid=False
            if level[j]!=b:
                words[b].append(('A' if level[j]<b else 'B',4))
            elif j>i:
                gaps[i] = len(words[b])
            elif gaps[j]!=len(words[b]):
                links[b].append((gaps[j],len(words[b])))
    ps = tuple((tuple(t),frozenset(g)) for t,g in zip(words,links))
    repeat = any(len(g)>len(set(g)) for g in links)
    matching = tuple(sorted((i,j) for i,j in pairs if w[i]=='<'))
    return ps,repeat,valid,matching

def unrestricted(ps,matching):
    """Decoder for the original lemma. The input matching refers to marked
    ranks in the expanded stream, with no ordinary positions supplied."""
    cursors = [iter(enumerate(p[0])) for p in ps]
    blocks = {}
    marks = []
    def insert(z):
        if z:
            i,(c,_) = next(cursors[z])
            assert c=='I'
            start = i+1
        else:
            start = 0
        blocks[z,start] = len(blocks)+len(marks)
        for i,(c,_) in cursors[z]:
            if c=='O':
                return
            if c=='D':
                insert(z+1)
            else:
                assert c in ('A','B')
                marks.append((len(blocks)+len(marks),z,c))
            blocks[z,i+1] = len(blocks)+len(marks)
    insert(0)
    assert all(not list(it) for it in cursors)
    arcs = []
    for i,j in matching:
        a,z,c = marks[i]
        b,k,d = marks[j]
        assert (c,d,k-z) in (('A','B',-1),('B','A',1))
        arcs.append((a,b,-1))
    for z,(_,g) in enumerate(ps):
        for i,j in g:
            arcs.append((blocks[z,i],blocks[z,j],z))
    for i,(a,b,z) in enumerate(arcs):
        for c,d,k in arcs[:i]:
            if k!=z and (a<c<b)!=(a<d<b):
                return False
    return True

def test(limit,both):
    hist = Counter()
    seen = {}
    example = {}
    for w,pairs in enumerate_words(limit,both):
        ps,repeat,valid,matching = project(w,pairs)
        # Discard expanded positions; retain only marker ranks.
        rank = {v:i for i,v in enumerate(t for t,c in enumerate(w) if c in '<>')}
        mate = tuple((rank[i],rank[j]) for i,j in matching)
        key = ps,mate
        hist['cases'] += 1
        hist['valid'] += int(valid)
        hist['repeated'] += int(repeat)
        hist['three_or_more'] += int(len(ps)>=3)
        hist['empty_visit'] += int('()' in w)
        if key in seen:
            hist['same_data'] += 1
            assert seen[key]==valid
        else:
            seen[key]=valid
        if both:
            assert unrestricted(ps,mate)==valid
        else:
            dec = bands.decode(ps)
            assert dec is not None and bands.admissible(dec)==valid,(w,pairs,ps)
            if not valid:
                for k in ('between','boundary'):
                    if bands.admissible(dec,**{k:False}):
                        hist['without_'+k] += 1
                        if k not in example or len(w)<len(example[k]):
                            example[k] = w
    assert hist['same_data'] and hist['repeated'] and hist['three_or_more']
    assert both or len(example)==2
    print('general' if both else 'FIFO',limit,dict(hist),'profiles+matching',len(seen),example,flush=True)

def mutants():
    # Verify relevance by looking only at profiles actually generated at N=3.
    original = bands.decode
    cases = {}
    def observe(ps):
        dec = original(ps)
        if dec and not bands.admissible(dec):
            for k in ('between','boundary'):
                if bands.admissible(dec,**{k:False}):
                    cases.setdefault(k,ps)
        return dec
    try:
        bands.decode = observe
        z = bands.count(3,'strip',1)
        assert bands.summary(3,'strip',z)==6
    finally:
        bands.decode = original
    assert len(cases)==2
    for k,ps in sorted(cases.items()):
        print('strip 3 width 1 passes without',k,ps)
    assert bands.decode((((('D',1),),frozenset()),)) is None
    for x in (1,-3,4):
        assert bands.decode((((('D',1),),frozenset()),
                             ((('I',x),('O',0)),frozenset()))) is None
    # Reversing a marked pair is invalid for the canonical decoder.
    assert bands.decode((((('B',4),('D',1)),frozenset()),
                         ((('I',-1),('A',4),('O',0)),frozenset()))) is None

if __name__=='__main__':
    import sys
    n = int(sys.argv[1]) if len(sys.argv)>1 else 12
    mutants()
    test(n,False)
    test(n,True)

"""Local adversarial test for augmentation of row paths; Python standard library."""
from itertools import product, permutations, combinations
from collections import Counter

def crosses(a,b):
    i,j=sorted(a)
    k,l=sorted(b)
    return i<k<j<l or k<i<l<j

def good(edges):
    return not any(crosses(a,b) for a,b in combinations(edges,2))

def fold(rows):
    for p in (0,1):
        if not good([(row[j],row[j+1]) for row in rows for j in range(p,len(row)-1,2)]):
            return False
    return True

def transpose(rows):
    return tuple(zip(*rows))

def maps(r,s):
    pages=[[],[],[],[]]
    state=[]
    def grow(unused):
        if not unused:
            yield tuple(tuple(state[j:j+s]) for j in range(0,r*s,s))
            return
        i,j=divmod(len(state),s)
        for x in sorted(unused):
            adds=[]
            if i: adds.append((2+(i-1)%2,(state[-s],x)))
            if j: adds.append(((j-1)%2,(state[-1],x)))
            if any(crosses(t,w) for p,w in adds for t in pages[p]): continue
            state.append(x)
            for p,w in adds: pages[p].append(w)
            yield from grow(unused-{x})
            for p,w in adds: pages[p].pop()
            state.pop()
    yield from grow(set(range(r*s)))

def encode(rows,blocks):
    # Keys (i,j) are zero-based indices of cells of rows i>0
    r,s=len(rows),len(rows[0])
    table=[1]*(r*s)
    for (i,j),z in blocks.items():
        table[rows[i][j]]=len(z)
    lo=[sum(table[:x]) for x in range(r*s)]
    out=[]
    for i,row in enumerate(rows):
        path=[]
        for j,x in enumerate(row):
            z=blocks.get((i,j),(0,))
            if len(z)>1 and j+1<s:
                # Compare against levels doubled to insert a fictitious level just above x.
                a,b=rows[i-1][j:j+2]
                if not crosses((2*a,2*x),(2*b,2*x+1)):
                    z=tuple(len(z)-1-v for v in z)
            path.extend(lo[x]+v for v in z)
        out.append(tuple(path))
    assert fold(out)
    banks=tuple(tuple(sorted(tuple(sorted((row[j],row[j+1])))
                              for row in out for j in range(p,len(row)-1,2))) for p in range(2))
    bits=tuple(row[0]>row[-1] for row in sorted(out,key=min))
    first=[row[0] for row in out]
    assert fold([first])
    return banks,bits,tuple(sorted(range(r),key=first.__getitem__))

def recover_paths(record):
    banks,bits,rho=record
    r=len(bits)
    n=sum(map(len,banks))+r
    graph=[[] for _ in range(n)]
    for p,bank in enumerate(banks):
        assert good(bank)
        for x,y in bank:
            graph[x].append((y,p))
            graph[y].append((x,p))
    paths,seen=[],set()
    for root in range(n):
        if root in seen or len(graph[root])!=1:continue
        q,path=root,[]
        while True:
            path.append(q)
            seen.add(q)
            rest=[v for v,p in graph[q] if v not in seen]
            if not rest:break
            q,=rest
        assert path[0]<path[-1]
        paths.append(path)
    assert len(paths)==r and len(seen)==n
    paths.sort(key=min)
    for row,bit in zip(paths,bits):
        if bit: row.reverse()
        assert all((y,j%2) in graph[x] for j,(x,y) in enumerate(zip(row,row[1:])))
    rows=[None]*r
    for i,row in zip(rho,sorted(paths)):
        rows[i]=row
    return rows

def decode(record,method):
    rows=recover_paths(record)
    s=len(rows[0])
    originals=[rows[0]]
    blocks={}
    for i,path in enumerate(rows[1:],1):
        loc=0
        actual=[]
        for j in range(s):
            start=loc
            if j==s-1:
                loc=len(path)
            else:
                a,b=originals[-1][j:j+2]
                if method=='prefix':
                    while abs(path[loc]-path[loc+1])==1 and crosses((a,path[loc]),(b,path[loc+1])):
                        loc+=2
                    loc+=1
                else:
                    loc+=1
                    while crosses((a,path[start]),(b,path[loc])):
                        loc+=1
            block=path[start:loc]
            assert len(block)%2==1
            assert sorted(block)==list(range(min(block),min(block)+len(block)))
            actual.append(block[-1] if method=='prefix' else block[0])
            if len(block)>1:
                if block[0]==max(block):
                    z=tuple(max(block)-v for v in block)
                else:
                    z=tuple(v-min(block) for v in block)
                blocks[i,j]=z
        originals.append(actual)
    index={x:j for j,x in enumerate(sorted(v for row in originals for v in row))}
    return tuple(tuple(index[v] for v in row) for row in originals),blocks

def check(r,s,extended=False):
    n=0
    snake=0
    checked=Counter()
    cells=list(product(range(1,r),range(s)))
    for rows in maps(r,s):
        n+=1
        if r==2 and not fold([tuple(rows[i][j] for j in range(s)
                      for i in [(j%2),1-(j%2)])]):snake+=1
        for method in ('prefix','suffix'):
            opts=[(0,),(0,1,2),(0,1,2,3,4)]
            if method=='suffix':opts.extend([(0,1,4,3,2),(0,3,2,1,4)])
            if extended:
                it=({a:v for a,v in zip(cells,q) if len(v)>1} for q in product(opts,repeat=len(cells)))
            else:
                it=({a:v for a in cells if (a in selected)} for selected in
                       (cells,cells[1::2],cells[::2],cells[:1],cells[-1:]) for v in opts[1:])
            for blocks in it:
                assert decode(encode(rows,blocks),method)==(rows,blocks)
                checked[method]+=1
    print(f"{r}x{s} orders {n}, prefix {checked['prefix']}, suffix {checked['suffix']}"
          +(f", fail snake {snake}" if r==2 else ""),flush=True)

if __name__=="__main__":
    assert __debug__
    for m in range(4):
        n=2*m+1
        patterns=[z for z in permutations(range(n)) if z[0]==0 and fold([(-1,)+z+(n,)])]
        print("size",n,len(patterns),flush=True)
    for dims in ((2,2),(2,3),(3,2),(2,4),(3,3),(2,5),(4,2)):
        check(*dims,extended=sum(dims)<=5)

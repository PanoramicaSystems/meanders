"""Independent profile round trip for the two-growing-sides note.
A slot is (row, column, 0 outgoing or 1 incoming). Axis 0 indexes row
disks and 1 indexes column disks. Python 3.10+, no external packages.
"""
from collections import defaultdict,Counter
from itertools import permutations
from functools import cache
from bisect import bisect_left
from blocks import maps,fold,transpose
from itertools import islice,combinations

@cache
def disk(n):
    # Boundary of an oriented neighbourhood of a path. The first hinge
    # is on the left of the directed order cycle, the next on the right.
    rot={}
    for j in range(n):
        hinges={t%2:t for t in (j-1,j) if 0<=t<n-1}
        a=[(j,0)]
        if 0 in hinges: a.append(('h',hinges[0],j))
        a.append((j,1))
        if 1 in hinges: a.append(('h',hinges[1],j))
        rot.update(zip(a,a[1:]+a[:1]))
    x=(0,0)
    out=[]
    while True:
        if x[0]=='h':
            _,t,j=x
            x=rot[('h',t,2*t+1-j)]
        else:
            out.append(x)
            x=rot[x]
        if x==(0,0): break
    assert len(out)==2*n
    return out

def disks(r,s,k):
    if k==0: return [[(i,j,d) for j,d in disk(s)] for i in range(r)]
    return [[(i,j,d) for i,d in disk(r)] for j in range(s)]

def add(p,x,y):
    assert x not in p and y not in p and x[-1]!=y[-1]
    p[x]=y
    p[y]=x

def faces(R,p):
    rot={}
    for row in R:
        a=[x for x in row if x in p]
        assert a
        rot.update(zip(a,a[1:]+a[:1]))
    assert len(rot)==len(p)
    used=set()
    ff=[]
    for d in rot:
        if d in used: continue
        a=[]
        x=d
        while x not in used:
            a.append(x)
            used.add(x)
            x=rot[p[x]]
        assert x==d
        ff.append(a)
    assert len(R)-len(p)//2+len(ff)==2
    return ff

def pins(r,s,k,all_edges):
    R=disks(r,s,k)
    q={x:y for x,y in all_edges.items() if x[k]!=y[k]}
    ff=faces(R,q)
    assert all(len(a)>=2 for a in ff)
    P={}
    for a in ff:
        if len(a)>2:
            for x in a:
                if x not in P: add(P,x,q[x])
    assert len(P)//2<=6*len(R)-12
    faces(R,P)
    return P

def tree_code(R,p):
    # First vertex is arbitrary. Traversal follows a spanning tree,
    # coding ends of non-tree edges by a parenthesis stack.
    visited={}
    stack=[]
    code=[]
    def visit(v,start):
        visited[v]=len(visited)
        row=[x for x in R[v] if x in p]
        if start is not None:
            i=row.index(start)
            row=row[i:]+row[:i]
        for x in row:
            y=p[x]
            label=(x[0],x[2])
            if x==start: code.append(('P',label))
            elif y[1] not in visited:
                code.append(('T',label))
                visit(y[1],y)
            elif stack and stack[-1]==x:
                stack.pop()
                code.append((')',label))
            else:
                stack.append(y)
                code.append(('(',label))
        code.append(('E',None))
    visit(0,None)
    assert not stack and len(visited)==len(R) and len(code)<=13*len(R)
    return code,visited

def uncode(code):
    stream=iter(code)
    stack=[]
    p={}
    n=0
    def visit(parent):
        nonlocal n
        v=n
        n+=1
        for op,label in stream:
            if op=='E': return
            i,d=label
            x=(i,v,d)
            if op=='P': add(p,parent,x)
            elif op=='T': visit(x)
            elif op=='(': stack.append(x)
            else: add(p,stack.pop(),x)
    visit(None)
    assert not stack
    return p

def sectors(R,p,k):
    # A free slot occupies the corner preceding the next pinned dart
    # in positive rotation. Longer faces permit loops only.
    lab={}
    for a in faces(R,p):
        for x in a: lab[x]=(min(a),x[k] if len(a)>2 else -1)
    out={}
    for row in R:
        nxt=next(x for x in row if x in p)
        for x in reversed(row):
            if x in p: nxt=x
            else: out[x]=lab[nxt]
    return out

def profile(r,s,coder,pr,pc):
    # Only pinned row links need actual slot order. A free slot needs
    # just its next pinned neighbour, never the order inside its bucket.
    # Build keys directly from the two monotone banks of disk(s).
    rank={x:t for t,x in enumerate(disk(s))}
    # coder[j] is a canonical *possible* physical position in its bucket.
    # No true physical order inside a bucket is required.
    R=[sorted(((i,j,d) for j in range(s) for d in (0,1)),
              key=lambda x:rank[coder[x[1]],x[2]]) for i in range(r)]
    A=sectors(R,pr,0)
    B=sectors(disks(r,s,1),pc,1)
    E=dict(pr)
    for x,y in pc.items():
        if x in E: assert E[x]==y
        E[x]=y
    g=defaultdict(lambda:[[],[]])
    for x in A:
        if x in B: g[A[x],B[x]][x[2]].append(x[:2])
    return E,[(sorted(g[t][0]),sorted(g[t][1])) for t in sorted(g)]

def choices(source,target):
    assert len(source)==len(target)<=3
    if len(source)==3:
        assert len(set(source)|set(target))==4
    def acyclic(p):
        for v in source:
            x=v
            while x in p:
                x=p[x]
                if x==v: return False
        return True
    out=[v for v in permutations(target) if acyclic(dict(zip(source,v)))]
    assert 1<=len(out)<=2
    return out

def column_key(j,marks):
    t=bisect_left(marks,j)
    return (t,int(j not in marks),j%2)

def recover_info(r,s,tree,edges,keys):
    pc=uncode(tree)
    pr={}
    marks=sorted({v[1] for edge in edges for v in edge})
    def translate(x):
        return (x[0],keys.index(column_key(x[1],marks)),x[2])
    for x,y in edges: add(pr,translate(x),translate(y))
    candidates=defaultdict(list)
    for j in range(s): candidates[column_key(j,marks)].append(j)
    coder=[candidates[key].pop() for key in keys]
    return profile(r,s,coder,pr,pc)

def encode(rows,stats):
    r,s=len(rows),len(rows[0])
    p={}
    seq=sorted(((i,j) for i in range(r) for j in range(s)),key=lambda x:rows[x[0]][x[1]])
    for x,y in zip(seq,seq[1:]+seq[:1]): add(p,x+(0,),y+(1,))
    pr=pins(r,s,0,p)
    pc=pins(r,s,1,p)
    tree,name=tree_code(disks(r,s,1),pc)
    def anon(x): return (x[0],name[x[1]],x[2])
    marks=sorted({x[1] for x in pr})
    keys=[column_key(j,marks) for j in sorted(name,key=name.get)]
    edges=[(x,y) for x,y in pr.items() if x[-1]==0]
    E,groups=recover_info(r,s,tree,edges,keys)
    goal={anon(x):anon(y) for x,y in p.items()}
    assert all(goal[x]==y for x,y in E.items())
    bits=[]
    for src,dst in groups:
        options=choices(src,dst)
        values=tuple(goal[x+(0,)][:2] for x in src)
        assert values in options
        stats['size'+str(len(src))]+=1
        if len(options)>1: bits.append(options.index(values))
    assert 2*len(bits)<=r*s
    stats['live_bits']+=len(bits)
    stats['ties']+=len(keys)!=len(set(keys))
    stats['ties_with_bits']+=bool(bits) and len(keys)!=len(set(keys))
    stats['renamed']+=any(k!=v for k,v in name.items())
    a=sorted(rows[0])
    return (r,s,tree,edges,keys,bits,anon(seq[0]+(0,))[:2],[a.index(x) for x in rows[0]])

def decode(record):
    r,s,tree,edges,keys,bits,start,first=record
    E,groups=recover_info(r,s,tree,edges,keys)
    consume=iter(bits)
    for src,dst in groups:
        options=choices(src,dst)
        for x,y in zip(src,options[next(consume) if len(options)>1 else 0]):
            add(E,x+(0,),y+(1,))
    assert next(consume,None) is None
    seq=[]
    x=start
    for _ in range(r*s):
        seq.append(x)
        x=E[x+(0,)][:2]
    assert x==start and len(set(seq))==r*s
    at=[j for i,j in seq if i==0]
    return tuple(tuple(seq.index((i,at[t])) for t in first) for i in range(r))

def inputs(r,s):
    if s<=4:
        # A cyclic level shift fixes the first cell to zero. All shifts
        # have the same pinned cycle. Enumerate one representative.
        from orders import edges
        groups=edges(r,s)
        tests=[[] for _ in range(r*s)]
        for g in groups:
            for (a,b),(c,d) in combinations(g,2):
                tests[max(a,b,c,d)].append((a,b,c,d))
        from blocks import crosses
        order=[0]
        def extend(free):
            if not free:
                yield tuple(tuple(order[t:t+s]) for t in range(0,r*s,s))
                return
            for j in free:
                t=len(order)
                order.append(j)
                if not any(crosses((order[a],order[b]),(order[c],order[d]))
                           for a,b,c,d in tests[t]):
                    yield from extend(free-{j})
                order.pop()
        yield from extend(set(range(1,r*s)))
    else:
        if (r,s)==(3,9): yield from islice(maps(r,s),500)
        # Products with a folded outer strip and alternating inner stacks.
        for (a,) in islice(maps(1,s),50):
            for (b,) in islice(maps(1,r),6):
                for byrow in (0,1):
                    if byrow:
                        m=tuple(tuple(b[i]*s+(a[j] if i%2==0 else s-1-a[j])
                                      for j in range(s)) for i in range(r))
                    else:
                        m=tuple(tuple(a[j]*r+(b[i] if j%2==0 else r-1-b[i])
                                      for j in range(s)) for i in range(r))
                    assert fold(m) and fold(transpose(m))
                    yield m

if __name__=='__main__':
    assert __debug__
    for r,s in ((3,3),(3,4),(3,9),(4,12)):
        stats=Counter()
        for rows in inputs(r,s):
            assert decode(encode(rows,stats))==rows
            stats['orders']+=1

        if s<=4: assert stats['orders']*r*s=={3:1368,4:15552}[s]
        print((r,s),dict(stats),flush=True)

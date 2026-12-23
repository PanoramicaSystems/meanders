"""Rotation-system encoder and decoder. Only JSON crosses the decoder interface.
Nonnegative integers are darts, negative integers are labelled boundary ports."""
from itertools import combinations
from collections import Counter
import json
from orders import systems, paths
R,B=0,1

def port(i): return -1-i
def link(E,a,b):
    assert a!=b and a not in E and b not in E
    E[a]=b
    E[b]=a

class Map:
    def __init__(self):
        self.rot={}
        self.E={}
        self.C={}
    def add(self,v,colors):
        self.rot[v]=list(range(4*v,4*v+len(colors)))
        self.C.update(zip(self.rot[v],colors))
        return self.rot[v]
    def around(self,d):
        row=self.rot[d//4]
        j=row.index(d)
        return row[j:]+row[:j]
    def next(self,d): return self.around(d)[1]
    def red(self,start):
        d=start
        out=[]
        while True:
            assert self.C[d]==R
            out.append(d)
            d,=[a for a in self.around(self.E[d])[1:] if self.C[a]==R]
            if d==start: break
            assert len(out)<len(self.rot)
        assert len(out)==len(self.rot)==len(set(x//4 for x in out))
        return out
    def read(self,start):
        seq=self.red(start)
        levels={x//4:i for i,x in enumerate(seq)}
        m=[[-1]*len(seq) for _ in range(2)]
        for j,d in enumerate(seq):
            bank=0
            for a in self.around(d)[1:]:
                if self.C[a]==R: bank+=1
                else:
                    assert m[bank][j]==-1
                    m[bank][j]=levels[self.E[a]//4]
            assert bank==1
        for g in m:
            stack=[]
            for i,j in enumerate(g):
                if j<0: continue
                assert g[j]==i and i!=j
                if i<j: stack.append(j)
                else: assert stack.pop()==i
            assert not stack
        assert paths(m)
        return tuple(map(tuple,m))

def sphere(m):
    H=Map()
    for v in range(len(m[0])):
        darts=H.add(v,[R]+([B] if m[0][v]>=0 else [])+[R]+([B] if m[1][v]>=0 else []))
        for bank in range(2):
            u=m[bank][v]
            j=1 if bank==0 else -1
            if 0<=u<v: link(H.E,darts[j],H.rot[u][j])
    for v in H.rot:
        link(H.E,4*v,next(x for x in H.rot[(v+1)%len(H.rot)][1:] if H.C[x]==R))
    return H

def split(H,S,tree,fold):
    # Regular neighbourhood of a tree. Non-tree edges between its
    # vertices contribute direct arcs in the complementary disk.
    first=4*min(S)
    d=first
    border=[]
    while True:
        if d in tree: d=H.next(H.E[d])
        else:
            border.append(d)
            d=H.next(d)
        if d==first: break
    assert set(border)=={x for v in S for x in H.rot[v] if x not in tree}
    A,Z=Map(),Map()
    for v,row in H.rot.items():
        (A if v in S else Z).add(v,[H.C[x] for x in row])
    to={}
    word=[]
    for x in border:
        to[x]=port(len(word))
        link(A.E,x,to[x])
        word.append(H.C[x])
        if x==fold:
            # Replace one transverse hit by three consecutive hits.
            i=len(word)
            link(Z.E,port(i-1),port(i))
            link(A.E,port(i),port(i+1))
            to[x]=port(i+1)
            word.extend([H.C[x]]*2)
    for a,b in H.E.items():
        if a>b: continue
        if a in tree: link(A.E,a,b)
        else: link(Z.E,to.get(a,a),to.get(b,b))
    return word,A,Z

def inside(P,order):
    partner={}
    for i in order:
        x=P.E[port(i)]
        while x>=0:
            same=[d for d in P.around(x)[1:] if P.C[d]==P.C[x]]
            if not same: break
            x=P.E[same[0]]
        partner[i]=port(x) if x<0 else None
    return partner

def gaps(active,word,c):
    for t,i in enumerate(active):
        if word[i]!=c: continue
        gap=[]
        for j in active[t+1:]+active[:t]:
            if word[j]==c:
                yield i,j,gap
                break
            gap.append(j)

def schedule(word,order,pair=None,code=None):
    # First pass knows interior pairings, second pass only the cap code.
    active=order.copy()
    steps=[]
    odd=sum(word)%2
    if pair is not None:
        pair=pair.copy()
        erase=None not in pair.values()
    else:
        mates={a:b for i,j in code[0] for a,b in ((i,j),(j,i))}
        erase=code[1]
    while active:
        counts=[sum(word[i]==c for i in active) for c in (R,B)]
        if odd and counts==[2,1]:
            i,j,g=next(t for t in gaps(active,word,R) if t[2])
            if pair is None: assert mates[i]==j and g[0] not in mates
            else: assert pair[g[0]] is None
            steps.append((i,j,g,True))
            break
        loose=sum(pair[i] is None for i in active) if pair is not None else 0
        opts=[]
        for c in (R,B):
            if counts[c]<2 or (odd and c==R and counts[R]==2): continue
            if pair is not None and counts[c]<max(counts): continue
            for i,j,g in gaps(active,word,c):
                if len(g)>2: continue
                if pair is None:
                    if mates.get(i)!=j: continue
                elif counts[c]>2:
                    if pair[i]==j or (loose==2 and pair[i] is pair[j] is None): continue
                opts.append((len(g),i,j,g))
        assert opts
        _,i,j,g=min(opts) if pair is not None else min(opts,key=lambda t:t[1])
        steps.append((i,j,g,False))
        if pair is not None:
            x,y=pair[i],pair[j]
            if x is not None: pair[x]=y
            if y is not None: pair[y]=x
        active.remove(i)
        active.remove(j)
    return steps,(sorted(sorted([i,j]) for i,j,_,_ in steps),erase)

def template(word,order,code):
    T=Map()
    tip={i:port(i) for i in order}
    root=None
    for c in (R,B):
        for k,i in enumerate(order):
            if word[i]!=c: continue
            run=[]
            for j in order[k+1:]+order[:k]:
                if word[j]==c: break
                run.append(j)
            for a,b in [(i,j) for j in run]+[(j,i) for j in run[::-1]]:
                u,v,w,x=T.add(len(T.rot),[word[a],word[b]]*2)
                link(T.E,tip[a],u)
                link(T.E,tip[b],x)
                tip[a]=w
                tip[b]=v
                if root is None: root=w
    assert len(T.rot)==2*len(order) and all(a>=0 for a in tip.values())
    last=tip[word.index(B)]
    steps,_=schedule(word,order,code=code)
    for i,j,g,stop in steps:
        d=tip[i]
        for h in g:
            c=word[i]
            old=tip[h]
            if stop:
                v,w,x=T.add(len(T.rot),[c,1-c,c])
            else:
                u,v,w,x=T.add(len(T.rot),[1-c,c,1-c,c])
                tip[h]=u
            link(T.E,old,w)
            link(T.E,d,x)
            d=v
        link(T.E,d,tip[j])
    assert len(T.rot)<=3*len(order)
    if code[1]:
        other=T.E.pop(last)
        assert other>=0 and other//4!=last//4
        del T.E[other]
        for a in [last,other]:
            T.rot[a//4].remove(a)
            del T.C[a]
    return T,root

def complete(P,word,order):
    data=inside(P,order)
    steps,code=schedule(word,order,pair=data)
    T,root=template(word,order,code)
    shift=4*len(T.rot)
    for v,row in P.rot.items():
        T.add(v+shift//4,[P.C[d] for d in row])
    attach={port(i):T.E.pop(port(i)) for i in order}
    for d in attach.values(): del T.E[d]
    def rename(d): return d+shift if d>=0 else attach[d]
    for a,b in P.E.items():
        if a<b: link(T.E,rename(a),rename(b))
    m=T.read(root)
    assert 2*len(paths(m))==sum(len(row)==3 for row in P.rot.values())+sum(word)%2+2*code[1]
    old=[d-shift for d in T.red(root) if d>=shift]
    return (m,code),old,steps!=schedule(word,order,code=code)[0]

def uncap(record,word,order,offset):
    m,code=record
    H=sphere(m)
    T,root=template(word,order,code)
    stack=[(root,0)]
    phi={}
    while stack:
        x,y=stack.pop()
        if x in phi:
            assert phi[x]==y
            continue
        phi[x]=y
        assert H.C[y]==T.C[x]
        stack.append((T.next(x),H.next(y)))
        if T.E[x]>=0: stack.append((T.E[x],H.E[y]))
    assert set(phi)==set(T.C) and len(set(phi.values()))==len(phi)
    added=set(phi.values())
    old=[d for d in H.red(0) if d not in added]
    mark={phi[T.E[port(i)]]:port(i) for i in order}
    P=Map()
    for x in old:
        v=x//4
        P.add(v+offset,[H.C[a] for a in H.rot[v]])
    def rename(x): return mark[x] if x in mark else x+4*offset
    for d,e in H.E.items():
        if d<e and (d not in added or d in mark):
            assert e not in added or e in mark
            link(P.E,rename(d),rename(e))
    return P,[rename(x) for x in old]

def decode(serial):
    word,records,index,rev=json.loads(serial)
    order=list(range(len(word)))
    A,left=uncap(records[0],word,order,0)
    Z,right=uncap(records[1],word,order[::-1],len(records[0][0][0]))
    H=Map()
    for P,Q in ((A,Z),(Z,A)):
        H.rot.update(P.rot)
        H.C.update(P.C)
        for x in P.C:
            y=P.E[x]
            U,V=Q,P
            while y<0:
                y=U.E[y]
                U,V=V,U
            if x<y: link(H.E,x,y)
    root=(left+right)[index]
    if rev: root,=[x for x in H.around(root)[1:] if H.C[x]==R]
    return H.read(root)

def trees(H):
    ed=[x for x,y in H.E.items() if x<y]
    n=len(H.rot)
    for v in H.rot: yield {v},set()
    for k in range(1,n-1):
        for L in combinations(ed,k):
            tree=set(L)|{H.E[x] for x in L}
            S={x//4 for x in tree}
            if len(S)!=k+1: continue
            seen={min(S)}
            for _ in range(k):
                seen.update([H.E[x]//4 for x in tree if x//4 in seen])
            if seen==S: yield S,tree

def run(n):
    stats=Counter()
    for m,parts in systems(n):
        H=sphere(m)
        assert H.read(0)==m
        stats['objects']+=1
        if n<=5: cuts=trees(H)
        else:
            cuts=((set(range(i)),{d for j in range(i-1) for d in (4*j,H.E[4*j])}) for i in range(1,n))
        for S,tree in cuts:
            blue=[a for a in H.C if H.C[a]==B and a//4 in S and a not in tree]
            if not blue:
                stats['no_blue']+=1
                continue
            for fold in (None,min(blue)):
                word,A,Z=split(H,S,tree,fold)
                order=list(range(len(word)))
                a,l,x=complete(A,word,order)
                b,r,y=complete(Z,word,order[::-1])
                total=len(paths(a[0]))+len(paths(b[0]))
                assert total<=len(parts)+1
                index=next(i for i,d in enumerate(l+r) if d//4==0)
                rev=(l+r)[index]!=0
                serial=json.dumps([word,[a,b],index,rev])
                assert decode(serial)==m
                stats['restored']+=1
                stats['triple']+=fold is not None
                stats['reversed']+=rev
                stats['odd']+=sum(word)%2
                stats['opened']+=a[1][1]+b[1][1]
                stats['red_max']=max(stats['red_max'],word.count(R))
                stats['redrawn']+=x or y
                stats['strict']+=total<len(parts)+1
                stats['direct']+=any(i<0 and j<0 for P in (A,Z) for i,j in P.E.items())
                if len(parts)==1: stats['one_blue_max']=max(stats['one_blue_max'],sum(word))
                if n==2 and fold is None:
                    broken=json.dumps([word,[a,b],index,not rev])
                    assert decode(broken)!=m
                    stats['direction_controls']+=1
    print(n,dict(stats),flush=True)
if __name__=='__main__':
    assert __debug__
    for n in range(2,7): run(n)

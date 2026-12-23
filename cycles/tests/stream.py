"""Test the pairing scan with optional vertices and loop weights by direct restrictions."""
from collections import Counter,defaultdict
from functools import cache
from itertools import chain
from disks import Map,examples,subsets,direct
from bracket import step,walk,pack

def table(g,S,nodes):
    T=Counter()
    V=set().union(*S)
    for H in subsets(S):
        d,labels,k,z=direct(V,H,g.W)
        if any(v>2 or (v==1 and x not in nodes) for x,v in d.items()):continue
        word=[]
        seen=set()
        for x in nodes:
            if d[x]==1:
                word.append(-1 if labels[x] in seen else 1)
                seen.add(labels[x])
            else:word.append(d[x])
        assert walk(word)[1]==[]
        T[tuple(word),len(H),z,k-len(V)+len(d)-len(seen)]+=1
    return T

def scan(A,f):
    D=Counter({(s,(),(),m,z,h):a for (s,m,z,h),a in A.items()})
    for _ in range(f):
        E=Counter()
        for (w,v,P,m,z,h),a in D.items():
            x=w[0]
            for y in {0:(0,2),2:(0,),1:(1,-1),-1:(1,-1)}[x]:
                extra=0
                if x==y==0:Q=P
                elif x==y==-1:
                    i=sum(r>0 for r in chain.from_iterable(P))
                    j=2*len(P)-i
                    if not i or not j:continue
                    if (-j,i) in P:
                        Q=tuple(t for t in P if t!=(-j,i))
                        extra=1
                    else:Q=step(P,x,y)
                else:Q=step(P,x,y)
                if Q is not None:E[w[1:],v+(y,),Q,m,z,h+extra]+=a
        D=E
    return D

def finish(X,Y,P,L,R,parent):
    deg=Counter()
    mate={}
    # Port identifications are evaluated by an explicit graph walk.
    graph=defaultdict(list)
    def link(a,b):
        graph[a].append(b)
        graph[b].append(a)
    for a,b in P:link(a,b)
    for side,word,nodes in [(1,X,L),(-1,Y,R)]:
        stack=[side*k for k in range(1,1+sum(side*t>0 for t in chain.from_iterable(P)))]
        for v,x in zip(nodes,word):
            deg[v]+=abs(x)
            if deg[v]>2:return None
            if x==1:stack.append((v,))
            if x==-1:link(stack.pop(),(v,))
        assert not stack
    loops=0
    seen=set()
    for a in graph:
        if a in seen:continue
        todo=[a]
        ends=[]
        while todo:
            v=todo.pop()
            if v in seen:continue
            seen.add(v)
            if len(graph[v])==1:ends.append(v[0])
            todo.extend(graph[v])
        if ends:
            u,v=ends
            mate[u]=v
            mate[v]=u
        else:loops+=1
    s=tuple(deg[v] if deg[v]!=1 else (1 if parent.index(v)<parent.index(mate[v]) else -1) for v in parent)
    return s,loops

def join(A,B,f,L,R,parent):
    right=defaultdict(list)
    for (s,m,z,h),b in B.items():right[s[:f]].append((s[f:],m,z,h,b))
    T=Counter()
    for (X,v,P,m,z,h),a in scan(A,f).items():
        for Y,n,t,k,b in right[v]:
            r=finish(X,Y,P,L,R,parent)
            if r is not None:
                w,c=r
                T[w,m+n,z+t,h+k+c]+=a*b
    return T

if __name__=='__main__':
    counts=Counter()
    for name,faces in examples():
        g=Map(faces)
        tab=cache(lambda S,w:table(g,S,w))
        for j,S in enumerate(g.cuts):
            if len(g.E)>6 and j%71:continue
            candidates=[A for A in subsets(S) if A in g.cuts and S-A in g.cuts]
            if len(g.E)>6:candidates=candidates[len(candidates)//2:len(candidates)//2+1]
            for A in candidates:
                B=S-A
                a,b,p,f,i,k=g.geometry(S,A,B,False,j)
                # Both child words start with F in the same order.
                l=a[::-1]
                got=join(tab(A,l),tab(B,b),f,l[f:],b[f:],p)
                assert got==tab(S,p)
                counts[i,k]+=1
        S=max(g.cuts,key=lambda s:len(g.cuts[s][0]))
        nodes=g.order(S,False,0)
        assert join(tab(S,nodes),tab(g.E-S,nodes),len(nodes),(),(),())==tab(g.E,())
        print(name,'root sites',len(nodes))
    print('internal scans by junctions',sorted(counts.items()))
    assert len(counts)==4

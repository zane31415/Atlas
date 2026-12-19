"""First split certificate for thresholds with free real weights. Standard Python."""
from functools import lru_cache
def variables(t,n):
    return tuple(i for i in range(n) if any((t>>x^t>>(x|1<<i))&1 for x in range(1<<n)))

def branches(t,n):
    V=variables(t,n)
    # For each variable record the bases of its increasing and decreasing edges.
    up={i:[] for i in V}
    dn={i:[] for i in V}
    for i in V:
        for x in range(1<<n):
            d=(t>>(x|1<<i)&1)-(t>>x&1)
            if d:(up if d>0 else dn)[i].append(x)
    B=sum(1<<i for i in V if up[i] and dn[i])
    def possible(S):
        # All nonzero edge directions in any one fibre must agree up to
        # one common reversal. Solve signs by a two-colour constraint graph.
        direction={}
        edges={i:[] for i in V if S>>i&1}
        for i in edges:
            for sig,L in [(1,up[i]),(-1,dn[i])]:
                for x in L:
                    j,z=direction.setdefault(x&~S,(i,sig))
                    if j==i:
                        if z!=sig:return False
                    else:
                        edges[i].append((j,sig*z))
                        edges[j].append((i,sig*z))
        choice={}
        for i in edges:
            if i not in choice:
                choice[i]=1
                queue=[i]
                while queue:
                    v=queue.pop()
                    for j,s in edges[v]:
                        if j not in choice:
                            choice[j]=s*choice[v]
                            queue.append(j)
                        elif choice[j]!=s*choice[v]:return False
        return True
    @lru_cache(None)
    def groups(S):
        if not S:return ()
        if possible(S):return (S,)
        best=tuple(1<<i for i in V if S>>i&1)
        u=(S-1)&S
        while u:
            if u&(S&-S) and possible(u):
                z=(u,)+groups(S^u)
                if len(z)<len(best):best=z
                if len(best)==2:break
            u=(u-1)&S
        return best
    return len(V),B,groups(B)
def bound(t,n,g):
    k,B,S=branches(t,n)
    return k+2*g-1+len(S)

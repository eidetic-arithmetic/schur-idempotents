"""Exact finite checks for the projection formulas and the operator-valued realization."""
from collections import deque
from itertools import permutations, product


class Group:
    def __init__(self, elements, multiply):
        self.elements = list(elements)
        ix = {g:i for i,g in enumerate(self.elements)}
        self.table = [[ix[multiply(g,h)] for h in self.elements] for g in self.elements]
        self.n = len(self.table)
        self.inv = [row.index(0) for row in self.table]

    def generate(self, generators):
        seen = {0}
        queue = deque([0])
        while queue:
            a = queue.popleft()
            for b in generators:
                c = self.table[a][b]
                if c not in seen:
                    seen.add(c)
                    queue.append(c)
        return frozenset(seen)

    def subgroups(self):
        trivial = frozenset([0])
        known, queue = {trivial}, deque([trivial])
        while queue:
            h = queue.popleft()
            for g in range(self.n):
                if g in h:
                    continue
                u = self.generate(h | {g})
                if u not in known:
                    known.add(u)
                    queue.append(u)
        return sorted(known,key=lambda h:(len(h),tuple(sorted(h))))


def symmetric(n):
    return Group(permutations(range(n)),lambda g,h:tuple(g[x] for x in h))


def subgroup_checks():
    g = symmetric(4)
    subs = g.subgroups()
    assert len(subs) == 30
    indices = []
    for h in subs:
        row = []
        for k in subs:
            meet = len(h & k)
            # The left-hand side counts actual entries in the two raw matrices.
            raw_trace = sum(g.table[x][g.inv[y]] in h and g.table[y][g.inv[x]] in k
                            for x,y in product(range(g.n),repeat=2))
            assert raw_trace == g.n*meet
            d = max(len(h),len(k))//meet
            assert raw_trace*d == max(g.n//len(h),g.n//len(k))*len(h)*len(k)
            row.append(d)
        indices.append(row)
    for i,j,k in product(range(len(subs)),repeat=3):
        assert indices[i][k] <= indices[i][j]*indices[j][k]
    print("S4: all 900 subgroup-pair trace identities and 27000 triangle inequalities passed.")
    for h in subs:
        coset_rep = [min(g.table[x][t] for t in h) for x in range(g.n)]
        for a,b in product(range(g.n),repeat=2):
            gens = {a,b,g.inv[a],g.inv[b]}
            # Neighbours of H in the undirected orbital graph, indexed by the
            # least representative of every distinct left coset.
            moves = {coset_rep[g.table[t][x]] for t in h for x in gens}
            u = g.generate(moves)
            orbit = {g.table[x][t] for x in u for t in h}
            assert orbit == g.generate(h|{a,b})
    print("S4: all 17280 marked orbital-graph transitivity identities passed.")


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def mm(a,b):
    bt = list(zip(*b))
    return [[dot(x,y) for y in bt] for x in a]


def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def tr(a):
    return sum(a[i][i] for i in range(len(a)))


def gram(a):
    return mm(list(zip(*a)),a)


def moments(a,deg):
    b = eye(len(a))
    sums = [len(a)]
    for _ in range(deg):
        b = mm(a,b)
        sums.append(tr(b))
    return sums


def charpoly_from_traces(ts,n):
    # Newton identities, descending leading coefficients, followed by reversal.
    coeff = [1]
    for k in range(1,n+1):
        c = -sum(coeff[k-i]*ts[i] for i in range(1,k+1))
        assert c%k == 0
        coeff.append(c//k)
    return coeff[::-1]


def pmul(a,b):
    v = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            v[i+j] += x*y
    return v


def conv(g,a,b):
    c = [0]*g.n
    for i,x in a:
        row = g.table[i]
        for j,y in b:
            c[row[j]] += x*y
    return [(i,x) for i,x in enumerate(c) if x]


def operator_blocks():
    q = symmetric(3)
    # Binary polynomial basis for F4 = F2[u]/(u^2+u+1).
    def prod4(a,b):
        raw = (a if b&1 else 0) ^ ((a<<1) if b&2 else 0)
        return raw ^ (7 if raw&4 else 0)
    def shear(g,h):
        x,z,t = g
        y,w,s = h
        return x^y,z^w^prod4(t,y),t^s
    p = Group(product(range(4),repeat=3),shear)
    group = Group(product(range(q.n),range(p.n)),
                  lambda g,h:(q.table[g[0]][h[0]],p.table[g[1]][h[1]]))
    def terms(values):
        return [sum(c for k,c in values if k==i) for i in range(q.n)]
    a = [[terms([(0,1),(1,2)]),terms([(3,-1)])],
         [terms([(5,1)]),terms([(0,1),(4,-1)])]]
    # The full signed integer function, with all row/column label sums distinct.
    out = {}
    quotient = [[0]*4 for _ in range(q.n)]
    for w,j in product(range(2),repeat=2):
        u,v = w,j*2
        for k in range(q.n):
            quotient[k][u^v] = a[w][j][k]
            for x in range(4):
                out[(k,(x,prod4(u,x),u^v))] = a[w][j][k]
    f = [(i,out.get((k,p.elements[h]),0)) for i,(k,h) in enumerate(group.elements)]
    f = [(i,c) for i,c in f if c]
    # Small predicted matrices use the unnormalized integer convolutions.
    m = [[a[w][j][q.table[x][q.inv[y]]] for j,y in product(range(2),range(q.n))]
         for w,x in product(range(2),range(q.n))]
    e = [[quotient[q.table[x][q.inv[y]]][u^v] for y,v in product(range(q.n),range(4))]
         for x,u in product(range(q.n),range(4))]
    mg,eg = (gram([[4*x for x in row] for row in mat]) for mat in (m,e))
    # Each regular singular value is scaled by |H|=4 before normalization.
    # Gram matrix on the full order-384 group has block Gram mg repeated 12 times,
    # the quotient Gram eg once, and 216 additional zero dimensions.
    degree = 1+len(mg)+len(eg)
    ms,es = moments(mg,degree),moments(eg,degree)
    annihilator = [0]+pmul(charpoly_from_traces(ms,len(mg)),
                           charpoly_from_traces(es,len(eg)))
    raw_gram = conv(group,[(group.inv[i],c) for i,c in f],f)
    power = [(0,1)]
    total = [0]*group.n
    for j,c in enumerate(annihilator):
        if j:
            power = conv(group,raw_gram,power)
        exact_trace = group.n*dict(power).get(0,0)
        assert exact_trace == 12*ms[j]+es[j]+(216 if j==0 else 0), j
        for i,value in power:
            total[i] += c*value
    assert not any(total)
    print("S3 x UT3(F4): all 384 kernel coordinates obey the degree-37 annihilator;")
    print("all 38 exact moments match the signed noncommuting coefficient-block formula.")


if __name__ == "__main__":
    subgroup_checks()
    operator_blocks()

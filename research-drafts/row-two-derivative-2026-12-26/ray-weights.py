"""Finite high-precision regression checks for ray-weights.md (not a proof)."""
from mpmath import mp

mp.dps = 90


def verify(n, loaded):
    q = mp.mpf(".768")
    b = [q**(-j) * (1 + loaded*mp.sin(2*j)/5) for j in range(n)]
    w = [b[j] * (1 + loaded*mp.cos(3*j)/4) for j in range(n)]
    w.append(b[-1]/q)
    z = [loaded * b[j] * (1+mp.sin(j))/25 for j in range(n)]
    c = [w[j+1]*mp.sqrt(b[j]*b[j+1]) for j in range(n-1)]
    D = mp.diag([b[j]*(w[j]+w[j+1]+z[j]) for j in range(n)])
    for j, t in enumerate(c):
        D[j,j+1] = D[j+1,j] = t
    lam, O = mp.eigsy(D)
    m = [O[0,j]**2 for j in range(n)]
    Q = [lam[j+1]/lam[j] for j in range(n-1)]
    K = [Q[j]**j*mp.sqrt(m[j+1]/m[j]) for j in range(n-1)]
    U, V = mp.zeros(n), mp.zeros(n)
    d = []
    for j in range(n):
        d.append(mp.sqrt(m[j])*mp.fprod(lam[j]-lam[i] for i in range(j)))
        for k in range(j+1):
            U[j,k] = mp.sqrt(m[j])*mp.fprod(lam[j]-lam[i] for i in range(k))/d[k]
            V[j,k] = d[j]/(mp.sqrt(m[k])*mp.fprod(
                lam[k]-lam[i] for i in range(j+1) if i != k))
    assert mp.norm(U*V-mp.eye(n)) < mp.mpf("1e-58")
    _, R = mp.qr(U)
    for i in range(n):
        if R[i,i] < 0:
            for j in range(i,n):
                R[i,j] = -R[i,j]
    err = mp.zero
    previous = mp.zero
    for i in range(n):
        curr = mp.zero
        if i < n-1:
            t = d[i+1]/d[i]
            err = max(err, abs(t*R[i+1,i+1]/R[i,i]/c[i]-1))
            curr = t*R[i,i+1]/R[i,i]
        err = max(err,abs((lam[i]+curr-previous)/D[i,i]-1))
        previous = curr
    assert err < mp.mpf("1e-44")
    J = [mp.zero]*n
    J[-1] = w[n]
    for i in reversed(range(n-1)):
        J[i] = 1/(1/w[i+1]+1/(J[i+1]+z[i+1]))
    # Evaluate the endpoint factor without using the weight ratios.
    factor = []
    for i in range(n):
        B = mp.sqrt(m[i])*lam[i]**i/mp.fprod(c[:i])
        delta = mp.fprod(b[j]*(w[j]+z[j]+J[j])/lam[j] for j in range(i+1))
        factor.append(B*delta*lam[i]**mp.mpf(".75")/(mp.sqrt(b[i])*J[i]))
    for i in range(n-1):
        ratio = K[i]*Q[i]**mp.mpf(".75")*(1+z[i+1]/J[i+1])
        assert abs(ratio*factor[i]/factor[i+1]-1) < mp.mpf("1e-55")
    print(n, "loaded" if loaded else "geometric", "relative error", mp.nstr(err,5))


if __name__ == "__main__":
    for loaded in (0, 1):
        verify(20, loaded)

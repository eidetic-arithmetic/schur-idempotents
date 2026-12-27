"""Check the spectral coordinates at the singleton crossing and under loading."""
import numpy as np


def check(q, scale):
    # U is lower triangular Toeplitz on this family. Compute a long finite QR.
    Q, K = q**-2, q**1.5 * scale
    n = 144
    u = np.ones(n)
    for i in range(1, n):
        u[i] = u[i-1]*K*Q**(1-i)/(1-Q**-i)
    ix = np.arange(n)
    gap = ix[:, None]-ix[None, :]
    U = np.where(gap >= 0, u[gap], 0.)
    O, R = np.linalg.qr(U)
    O *= np.sign(np.diag(R))
    k = n//2
    # Only include a local band so powers do not amplify far-field roundoff.
    g = np.arange(-60,61)
    v = O[k+g,k]
    assert abs(v@v - 1) < 1e-11
    assert np.max(abs(v-O[k+1+g,k+1])) < 1e-10
    assert abs(np.sum(Q**g*v*v)-(1+Q*K*K)) < 1e-9
    assert abs(np.sum(Q**g*v*O[k+g,k+1])-Q*K) < 1e-9
    root = np.sqrt(Q)
    d = np.sum(root**g*v*v)
    b = d*np.sum(root**(-g)*v*v)
    t = 1.2750741255857764
    z = (1-K*Q**.75)*(1-K*Q**.25)
    if scale == 1:
        assert abs(b-t*t) < 1e-10
        assert abs(d*d-t*t*(1+Q*K*K)/2) < 1e-10
    else:
        assert z > 0 and b < t*t
    print(f"scale {scale}, normalized grounding {z:.8g}, price product {b:.12g}")


if __name__ == "__main__":
    for scale in (1, .85):
        check(.76806244862598, scale)

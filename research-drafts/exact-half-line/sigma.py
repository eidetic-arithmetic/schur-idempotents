"""An enclosure for the double ray with one leaf. See rays.tex."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

from rays import matrix_product, round_trial, SCALE, require
from ends import check_pi
import numpy as np
from scipy.linalg import svd


def mask(n):
    # Rows are the pendant, then odd distances on the two arms.
    # Columns are the center, then even positive distances on the two arms.
    m = n//2
    a = np.zeros((1+n, 1+n), dtype=np.int64)
    a[0, 0] = 1
    for start in (1, 1+m):
        for j in range(m):
            a[start+j, start+j] = 1
            a[start+j, start+j-1 if j else 0] = 1
    return a


def trial(weights):
    # Split the two arms into their symmetric and antisymmetric parts.
    # The bidiagonal QR solver is useful for very small positive weights.
    x = np.array(weights, float)/10**30
    n = len(x)-2
    m = n//2
    b = np.eye(m+1)+np.eye(m+1, k=-1)
    b[1, 0] = np.sqrt(2)
    row, col, pol = [], [], []
    for shift in (0, 1):
        w = x[2*shift:]
        s, t = w[::2], w[1::2]
        u, lam, vt = svd(s[:, None]*b[shift:, shift:]*t,
                         full_matrices=False, lapack_driver="gesvd")
        row.append(u*np.sqrt(lam)/s[:, None])
        col.append(vt.T*np.sqrt(lam)/t[:, None])
        pol.append(u@vt)
    r = 1/np.sqrt(2)
    q = np.eye(n+1)
    q[1:, 1:] = np.kron([[r, r], [r, -r]], np.eye(m))

    def join(blocks):
        z = np.zeros_like(q)
        z[:m+1, :m+1], z[m+1:, m+1:] = blocks
        return q@z

    return (round_trial(join(row)), round_trial(join(col)),
            round_trial(join(pol)@q.T))


def check():
    check_pi()
    w = list(map(int, Path(__file__).with_name("sigma.weights").read_text().split()))
    n = len(w)-2
    require(n == 360, "length")
    a = mask(n)
    row, col, polar = trial(w)
    residual = abs(a.astype(object)*SCALE**2 - matrix_product(row, col))
    r = (row.astype(object)**2).sum(1)+residual.sum(1)
    c = (col.astype(object)**2).sum(1)+residual.sum(0)
    upper = F(max(r.max(), c.max()), SCALE**2)
    gram = matrix_product(polar, polar)
    bound = isqrt(int(abs(gram).sum(1).max()))+1
    x = np.array([w[0]]+2*w[2::2], dtype=object)
    y = np.array([w[1]]+2*w[3::2], dtype=object)
    num = x @ (a*polar).astype(object) @ y
    den2 = (x @ x)*(y @ y)*bound**2
    lo, hi = F("1.27470512367"), F("1.27470512368")
    require(num > 0 and den2 > 0 and F(num**2, den2) > lo**2, "lower")
    ratio, k = F(1047, 1000), 22
    cost = (ratio+1/ratio)/2
    require(cost**2 >= 1+F(1, k*k) and F("1.273240")*cost < lo, "overlap")
    require(upper**2*(1+k*k*ratio**(2-2*n)) < hi**2, "upper")
    print("Certified 1.27470512367 < sigma < 1.27470512368")


if __name__ == "__main__":
    check()

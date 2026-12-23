"""Decimal check for the closed winding formula. Requires python-flint."""

from flint import arb, ctx

from arm_table import constants, require
from precision import masses


def winding():
    sigma, r = constants()
    rho = r*r
    d = 2*r/(1+rho)
    p = masses()
    ratio = p[1500]/(d*r**1499*p[0])*arb(0, "1e-37").exp()
    value = 4*sigma*ratio*((1-rho)/(1+rho))**2
    require(abs(value-arb("0.4196940319748172018980489256088234"))
            < arb("1e-34"), "winding")
    return value


if __name__ == "__main__":
    ctx.prec = 224
    print("W/a", winding())

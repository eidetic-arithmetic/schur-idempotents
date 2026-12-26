"""Check the six cuts and produce the bare-ray variant of sided-high.cpp.

Run python3 sided-middle.py > /tmp/middle.cpp, then compile and run with
the same flags as for sided-high.cpp. See sided-middle.tex for all bounds.
"""

from pathlib import Path
from flint import arb, ctx


def check(condition):
    if not condition:
        raise ArithmeticError("bare continuation certificate")


def price(n):
    q = (arb(n)/1000)**2
    p = sum(q**j * (1+q**(2*j+1))/(1-q**(2*j+1))**2 for j in range(100))
    p += arb(0, 2*q**100/(1-q))
    return (2*(1+q)/(1-q)**2/p).sqrt()


ctx.prec = 100
check(price(828) > arb(1276829)/10**6)
for j, c in enumerate([250, 240, 228, 217, 205, 193]):
    u = (-(price(836+8*j)*arb.pi()/4).acosh()*4).exp()
    check(u < 1-arb(c)/1000)

# Each replacement is local and must find the indicated number of matches.
src = Path(__file__).with_name("sided-high.cpp").read_text()
for a, b in [
    ("int M=44", "int M=64"),
    ("list[8]={340,327,315,302,288,275,275,275}",
     "list[6]={250,240,228,217,205,193}"),
    ("740+8*p", "828+8*p"),
    ("gap=0.2", "gap=0.15"),
    ("gap=.20", "gap=.15"),
    ("V=I(0.32,1)", "V=I(0.20,1)"),
    ("(.20,.84)", "(.14,.84)"),
    ("(1.5,6)", "(1,6)"),
    ("(.2,high", "(.15,high"),
    ("(0.2)*zeta", "(0.15)*zeta"),
    ("sym(.00021)", "sym(LOW==868?.0004:LOW==860?.00017:LOW==852?.00014:.000075)"),
    ("sym(.00003)", "sym(LOW==868?.00007:LOW==860?.000026:LOW==852?.000022:.000012)"),
    ("constexpr double radius=.014;", "double radius=.014;"),
    ("    ROOT=1;", "    radius=p<3?.012:.014;\n    ROOT=1;"),
    ("Grid(702)", "Grid(1022)"),
    ("j<416?128:j<584?48:11", "j<624?192:j<904?80:11"),
    ("if(depth>=12)", "if(depth>=6)"),
    ("sym(20)", "sym(32)"),
    ("sym(.00002)", "sym(.00003)"),
    ("for(int j=0;j<=M;j+=2)if(prices[j].h>=1.2782)return -5;",
     "if(prices[0].h>10)return -5;"),
    ("I(.25,1.125),I(.375,1.1875),I(.5,1.4375)",
     "I(.1875,1.125),I(.3125,1.1875),I(.4375,1.5)"),
    ("max(i-1,6)", "max(i-1,5)"),
    ("max(j-1,8);k<23", "max(j-1,7);k<24"),
    ("argv[2]):8", "argv[2]):6"),
    ("hi<=8", "hi<=6"),
    ("argv[3]):4", "argv[3]):3"),
    ("4<=a&&", "3<=a&&")
]:
    check(src.count(a) == (3 if a == "sym(20)" else 1))
    src = src.replace(a, b)
print(src, end="")

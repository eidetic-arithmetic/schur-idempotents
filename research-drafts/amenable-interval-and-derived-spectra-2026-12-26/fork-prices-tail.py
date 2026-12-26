"""Rational tests for the high-price diagonal comparison in fork-prices-tail.tex."""
from fractions import Fraction as Q

PRICE = Q('1.2797')
TAIL = Q('1.27499848771672')
RATIO = Q(71, 100)
UNITS = 10**20


def require(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def round_down(value):
    return (UNITS*value.numerator)//value.denominator


def bounds(left, right):
    # P is the divisor series written as a sum of positive rational functions.
    lower_p = 0
    for n in range(41):
        power = left**(2*n+1)
        lower_p += round_down(left**n*(1+power)/(1-power)**2)

    # S enters with a minus sign. Keep every denominator bounded above.
    lower_s = 0
    for n in range(1, 21):
        numerator = 2*(1-right)**2*left**(3*n-1)
        denominator = (1+right**n)*(1-left**(2*n-1))*(1-left**(2*n+1))
        lower_s += round_down(numerator/denominator)

    difference = max(Q(0), Q(1, 2)-Q(lower_s, UNITS))
    upper_derivative_squared = ((1+right)**3*difference**2
                                /((1-right)**4*Q(lower_p, UNITS)))
    beta_lower = left/(1+left)**2
    lower_threshold = Q(1, 2)+beta_lower/4+Q(79, 200)
    return upper_derivative_squared, lower_threshold**2


def check():
    hyperbolic_cosine = PRICE/TAIL
    fourth_angle = 8*hyperbolic_cosine**4-8*hyperbolic_cosine**2+1
    require(fourth_angle > (RATIO+1/RATIO)/2, 'Chebyshev ratio bound')
    require(Q(79, 200)**2 < (1-PRICE**-4)/4, 'diagonal allowance')
    stack = [(Q(0), RATIO)]
    tested = 0
    while stack:
        left, right = stack.pop()
        upper, lower = bounds(left, right)
        if upper < lower:
            tested += 1
            continue
        require(right-left > Q(1, 10**6), ('Lambert derivative bound', left, right))
        middle = (left+right)/2
        stack.extend(((left, middle), (middle, right)))
    print(f'Diagonal dominance verified on {tested} rational intervals covering [0, 71/100].')


if __name__ == '__main__':
    check()

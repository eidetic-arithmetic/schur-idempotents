#!/usr/bin/env python3
"""Certify the finite relaxed-ray calculation with outward-rounded integers."""

from dataclasses import dataclass


SCALE = 10**50


def ceil_div(numerator, denominator):
    return -(-numerator // denominator)


@dataclass(frozen=True)
class Interval:
    """Closed interval with endpoints given in units of 1/SCALE."""

    lower: int
    upper: int

    def __add__(self, other):
        return Interval(self.lower + other.lower, self.upper + other.upper)

    def __neg__(self):
        return Interval(-self.upper, -self.lower)

    def __sub__(self, other):
        return self + -other

    def __mul__(self, other):
        products = [
            left * right
            for left in (self.lower, self.upper)
            for right in (other.lower, other.upper)
        ]
        return Interval(min(products) // SCALE, ceil_div(max(products), SCALE))

    def __truediv__(self, other):
        if other.lower <= 0:
            raise ValueError("Division requires a strictly positive denominator")
        endpoints = [
            (SCALE * numerator, denominator)
            for numerator in (self.lower, self.upper)
            for denominator in (other.lower, other.upper)
        ]
        return Interval(
            min(numerator // denominator for numerator, denominator in endpoints),
            max(ceil_div(numerator, denominator) for numerator, denominator in endpoints),
        )


def decimal(value):
    """Parse an exact decimal representable at the working scale."""
    whole, point, fraction = value.removeprefix("-").partition(".")
    if len(fraction) > 50:
        raise ValueError(f"Too many decimal places in {value}")
    scaled = int(whole or "0") * SCALE
    if point:
        scaled += int(fraction.ljust(50, "0"))
    scaled = -scaled if value.startswith("-") else scaled
    return Interval(scaled, scaled)


def bounds(lower, upper):
    return Interval(decimal(lower).lower, decimal(upper).upper)


def powers(base, limit):
    result = [decimal("1")]
    for _ in range(limit):
        result.append(result[-1] * base)
    return result


def display(endpoint):
    whole, fraction = divmod(abs(endpoint), SCALE)
    sign = "-" if endpoint < 0 else ""
    return f"{sign}{whole}.{fraction:050d}"


def certify(name, computed, expected):
    if not expected.lower <= computed.lower <= computed.upper <= expected.upper:
        raise ArithmeticError(f"{name} lies outside the required enclosure")
    print(f"{name} in [{display(computed.lower)}, {display(computed.upper)}]")


def main():
    # lambert.tex, Section 1 ("The transition"), after the definitions of F and T.
    r = bounds(".8763917209935206", ".8763917209935207")
    t = bounds("1.27507412558577", "1.27507412558578")
    one = decimal("1")
    two = decimal("2")
    zero = decimal("0")

    q = r * r
    q_power = powers(q, 319)
    r_power = powers(r, 159)
    complement = one - q
    positive = [
        t * complement * q_power[j] / (two * (one - q_power[2 * j + 1]))
        for j in range(80)
    ]
    # e is stored in the order of indices -80 through 79.
    e = [-entry for entry in reversed(positive)] + positive

    a = sum((entry * entry for entry in e), zero) - one
    b = t * a
    for n in range(1, len(e)):
        weight = (
            -t * q_power[2 * n - 1] * complement * complement
            * (r_power[n] + one / r_power[n])
            / (two * (one - q_power[2 * n - 1]) * (one - q_power[2 * n + 1]))
        )
        correlation = sum((left * right for left, right in zip(e, e[n:])), zero)
        b += two * weight * correlation

    certify("a", a, bounds("-.045224", "-.045223"))
    certify("b", b, bounds(".001507", ".001508"))


if __name__ == "__main__":
    main()

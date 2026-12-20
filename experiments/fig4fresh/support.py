# SPDX-License-Identifier: MIT
"""Exploratory four-ion thermal support arithmetic. No dynamics."""
from fractions import Fraction
import json
from math import comb, prod, sqrt


def point(name, size, mass, squared_mass, total):
    b = sqrt(total - squared_mass)
    return dict(support=name, spin_dimension=size, retained=float(mass),
                omitted_hs=b, width_ratio_minus_one_D200=(1+sqrt(200)*b)**2-1)


def compare():
    q = (Fraction(7, 17),) + (Fraction(1, 2),)*3
    total = prod((1-r)/(1+r) for r in q)
    k, c = 16, 8
    # i in mode one, j shared among the last three modes.
    shells = [(comb(j+2, 2), (1-q[0])*q[0]**i * q[1]**(j+3))
              for i in range(k+1) for j in range(k+1-i)]
    cap = point("total <= 16", 2*sum(m for m, _ in shells), sum(m*w for m, w in shells),
                sum(m*w*w for m, w in shells), total)
    box = point("each <= 8", 2*(c+1)**4, prod(1-r**(c+1) for r in q),
                total*prod(1-r**(2*c+2) for r in q), total)
    return [cap, box]


if __name__ == "__main__":
    print(json.dumps(compare(), indent=1))

"""Local exact changes to stored native parent nets. Unit = mm."""

from fractions import Fraction as F
import numpy as np
import math


def ratio(x):
    x = F(x)
    return [x.numerator, x.denominator]


def encode(net):
    den = math.lcm(*(x.denominator for x in net.flat))
    ints = [int(x * den) for x in net.flat]
    g = math.gcd(*ints)
    assert all(-(1 << 127) <= i // g < 1 << 127 for i in ints)
    return np.array([i // g for i in ints], object).reshape(-1, 4).tolist()

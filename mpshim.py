"""Stand-in for the few mpmath calls the verifier uses: stdlib Decimal at 60 digits."""
from decimal import Decimal, getcontext
getcontext().prec = 60


class _MP:
    dps = 60


mp = _MP()


def mpf(x):
    return x if isinstance(x, Decimal) else Decimal(str(x))


def sqrt(x):
    return mpf(x).sqrt()


def cbrt(x):
    x = mpf(x)
    y = Decimal(repr(float(x) ** (1.0 / 3)))
    for _ in range(100):
        y = y - (y * y * y - x) / (3 * y * y)
    return y


def nstr(x, n):
    return ("%." + str(n) + "g") % float(x)

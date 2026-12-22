"""Low-density sign and downward-crossing tests with scaled derivatives."""

from body import R, box
from collections import Counter


class Jet:
    # f, f'/p^2, f''/p^2, f'''/p^2 where ' is d/d log x. All are pointwise.
    def __init__(self, x, a=0, b=0, c=0):
        self.x = R(x)
        self.a = R(a)
        self.b = R(b)
        self.c = R(c)

    def __neg__(self):
        return Jet(-self.x, -self.a, -self.b, -self.c)

    def __add__(u, v):
        if not isinstance(v, Jet):
            return Jet(u.x + v, u.a, u.b, u.c)
        return Jet(u.x + v.x, u.a + v.a, u.b + v.b, u.c + v.c)

    __radd__ = __add__

    def __sub__(u, v):
        return u + (-v)

    def __rsub__(u, v):
        return -u + v

    def __mul__(u, v):
        if not isinstance(v, Jet):
            return Jet(u.x * v, u.a * v, u.b * v, u.c * v)
        return Jet(
            u.x * v.x,
            u.x * v.a + u.a * v.x,
            u.b * v.x + 2 * scale * u.a * v.a + u.x * v.b,
            u.c * v.x + 3 * scale * (u.b * v.a + u.a * v.b) + u.x * v.c,
        )

    __rmul__ = __mul__

    def __rtruediv__(v, u):
        if not isinstance(u, Jet):
            u = Jet(u)
        x = u.x / v.x
        a = (u.a - x * v.a) / v.x
        b = (u.b - 2 * scale * a * v.a - x * v.b) / v.x
        c = (u.c - 3 * scale * (b * v.a + a * v.b) - x * v.c) / v.x
        return Jet(x, a, b, c)

    def __truediv__(u, v):
        if not isinstance(v, Jet):
            return u * (R(1) / v)
        return v.__rtruediv__(u)


def fn(d, y, s, p):
    r = p * s
    a = p - 2 * r
    j = 4 - 2 * y - 3 * d - 2 * s * d / (1 - 2 * s)
    J = j * (1 - r) + 2 * d * a
    N = j + d * a * (3 + r) / 2
    m = (d * a - r * j) / J
    h = d * (1 + r) / J
    return J, N, m, ((4 - 2 * y) * (1 - d) * h, 2 * y * h, -s * h, p * (h - m))


def chk(z, p, y, s, debug=False):
    global scale
    scale = p**2
    d = z * scale
    if d > R("0.02"):
        return "skip"
    values = [d, y, s, p]
    J, N, m, F = fn(*values)
    if not (J > 0 and N > 0):
        return None
    h = z * (1 + p * s) / J
    mp = (d * (1 - 2 * s) - s * (4 - 2 * y - 3 * d - 2 * s * d / (1 - 2 * s))) / J
    FS = ((4 - 2 * y) * (1 - d) * h, 2 * y * h, -s * h, p * h - mp)
    jets = [Jet(v, f) for v, f in zip(values, FS)]
    J, N, m, F = fn(*jets)
    for v, f in zip(jets, F):
        v.b = f.a
    J, N, m, F = fn(*jets)

    def lb(u):
        return u.b / u.x - scale * (u.a / u.x) ** 2

    Q = -m.a + lb(N) - lb(J)
    if Q > 0:
        return "+"
    if Q < 0:
        return "-"
    for v, f in zip(jets, F):
        v.c = f.b
    J, N, m, F = fn(*jets)

    def lc(u):
        return (
            u.c / u.x - 3 * scale * u.b * u.a / u.x**2 + 2 * scale**2 * (u.a / u.x) ** 3
        )

    Q1 = -m.b + lc(N) - lc(J)
    if debug:
        print(Q, Q1)
    if Q1 < 0:
        return "down"


def lowrun():
    y = box(".046", ".055")
    s = box(".030", ".039")
    out = Counter()

    def go(a, b, l, r, t=0):
        inputs = (box(a, b), box(l, r), y, s)
        z = chk(*inputs)
        if z:
            out[z] += 1
        elif t >= 24:
            print("failed", inputs)
            chk(*inputs, debug=True)
            raise ValueError
        elif (b - a) > max(0.002, a) * (r - l):
            go(a, (a + b) / 2, l, r, t + 1)
            go((a + b) / 2, b, l, r, t + 1)
        else:
            go(a, b, l, (l + r) / 2, t + 1)
            go(a, b, (l + r) / 2, r, t + 1)

    go(0, 1 / 16384, 0, 0.75)
    go(0, 1 / 16, 0.75, 1)
    print(out)


if __name__ == "__main__":
    lowrun()

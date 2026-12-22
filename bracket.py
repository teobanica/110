"""Existence at two densities and a closer enclosure of any curvature zero."""

from low import chk, box, R
from collections import Counter


def check_location():
    y = box(".046", ".055")
    v = box(".98", "1")
    b = box(".10", ".12")
    for u, sign in [(".07", "+"), (".15", "-")]:
        x = R(u)
        for i in range(64):
            s = (R(30) + 9 * box(i, i + 1) / 64) / 1000
            z = x * s * (1 - 2 * s) * (y.exp() * v).sqrt()
            p = box(".75", "1")
            for _ in range(6):
                p = 1 / (1 + s * (b * v * (1 - 2 * s) / (z * p)).log())
            if chk(z, p, y, s) != sign:
                raise ArithmeticError(i, u, z, p, s, chk(z, p, y, s))
        print("x =", u, sign)
    # Opposite signs and uniqueness place the root between the two slices.
    # Throughout this smaller interval 1/1024 < z < 1/128 and p > 3/4.
    c = Counter()

    def step(i, j, l, h, depth=0, b=b, y=y):
        z = box(i, j)
        s = box(l, h)
        p = box(".75", "1")
        for _ in range(6):
            p = 1 / (1 + s * (b * v * (1 - 2 * s) / (z * p)).log())
        V = 1 - z * p**2
        w = (y.exp() / V).sqrt().sqrt()
        A = 1 / (s * w)
        if A > 31 or A < 26:
            c["outside"] += 1
            return
        x = z / (s * (1 - 2 * s) * (y.exp() * V).sqrt())
        u = x * s * p
        if x > R(".087") and x < R(".120") and u > R(".0024") and u < R(".0042"):
            c["enclosed"] += 1
            return
        if chk(z, p, y, s) in ("+", "-"):
            c["strict sign"] += 1
            return
        if depth == 11:
            for a in range(40, 48):
                step(i, j, l, h, depth + 1, box(a, a + 1) / 400, y)
            return
        if depth == 14:
            for a in range(46, 55, 3):
                step(i, j, l, h, depth + 1, b, box(a, a + 3) / 1000)
            return
        if depth >= 24:
            raise ArithmeticError("Unresolved root position", z, p, s, x, u)
        if (j - i) * l > (h - l) * i:
            m = (i + j) / 2
            step(i, m, l, h, depth + 1, b, y)
            step(m, j, l, h, depth + 1, b, y)
        else:
            m = (l + h) / 2
            step(i, j, l, m, depth + 1, b, y)
            step(i, j, m, h, depth + 1, b, y)

    step(1 / 1024, 1 / 128, 1 / 32, 5 / 128)
    print("Location boxes", dict(c))


if __name__ == "__main__":
    check_location()

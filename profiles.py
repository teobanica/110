"""Section 8. Numerical illustrations in the Gaussian Popov model.
Run with --tex to print the four lists of coordinates used in the paper.
"""

import argparse
from mpmath import mp
from predict import b, delta, lz, w0

scale = 4 * mp.pi * lz**2  # x = scale * n, for n in atoms per square micrometer
nb = mp.mpf("12.5")


class Profile:
    def __init__(self, a):
        self.A = mp.sqrt(2 * mp.pi) * lz / (a * mp.mpf(".00005291772109"))

    def state(self, w):
        """Return x and c^2 on the stationary branch of Section 1."""
        A = self.A
        y = delta * w**2
        d = 1 - mp.exp(y) / w**4
        s = 1 / (A * w)
        R = w**2 * mp.exp(-y) * d * s / (1 - 2*s)
        L = mp.lambertw(b * mp.exp(A*w) / (w**2 * R))
        r = 1 / L
        q = (A*w - 2) * r
        j = 4 - 2*y - 3*d - 2*s*d/(1 - 2*s)
        J = j * (1 - r) + 2*d*q
        N = j + d*q*(3 + r)/2
        return R * L**2, R * L * N / J

    def density(self, w):
        return self.state(w)[0] / scale

    def width(self, n):
        w = mp.findroot(lambda W: self.density(W) - n,
                        (w0 + mp.mpf(".00001"), w0 + mp.mpf(".11")))
        x, c2 = self.state(w)
        assert w > w0 and c2 > 0 and abs(x / (n*scale) - 1) < mp.mpf("1e-28")
        return w

    def ratio(self, w):
        x, c2 = self.state(w)
        return mp.sqrt(self.A * c2 / x)

    def slope(self, w):
        return (mp.diff(lambda W: mp.log(self.state(W)[1]), w) /
                (2 * mp.diff(lambda W: mp.log(self.density(W)), w)))

    def curvature(self, w):
        return (mp.diff(self.slope, w) /
                mp.diff(lambda W: mp.log(self.density(W)), w))

    def fixed(self, n):
        """Frozen width w0, real branch L > 1."""
        L = -mp.lambertw(-scale * n * w0**2 * mp.exp(-self.A*w0) / b, -1)
        assert L > 1
        return mp.sqrt(self.A / (L-1)), L * (L+1) / (2*(L-1)**4)

    def landmarks(self):
        w1 = mp.findroot(self.curvature, (w0 + mp.mpf(".0004"), w0 + mp.mpf(".0018")))
        wm = mp.findroot(lambda w: self.slope(w) - mp.mpf(".5"),
                         (mp.mpf("1.02"), mp.mpf("1.05")))
        wb = self.width(nb)
        assert w0 < w1 < wm < wb and self.curvature(wm) < 0
        assert mp.mpf(".978") < self.ratio(wb) < mp.mpf(".987")
        return (self.density(w1), self.density(wm), self.ratio(wm),
                self.curvature(wb), 1 / self.ratio(wb), mp.mpf(".99") / self.ratio(wb))


def coordinates():
    p = Profile(348)
    # First panel in n and 1000 K. Second panel in log10(n) and c/c_mf.
    variable_k, frozen_k, variable_c, frozen_c = [], [], [], []
    for n in mp.linspace(mp.mpf(".02"), mp.mpf(".5"), 65):
        variable_k.append((n, 1000 * p.curvature(p.width(n))))
        frozen_k.append((n, 1000 * p.fixed(n)[1]))
    for t in mp.linspace(mp.log10(mp.mpf(".02")), mp.log10(16), 97):
        n = 10**t
        variable_c.append((t, p.ratio(p.width(n))))
        frozen_c.append((t, p.fixed(n)[0]))
    for points in (variable_k, frozen_k, variable_c, frozen_c):
        print(" ".join(f"({float(x):.6f},{float(y):.7f})" for x, y in points))


def doubling():
    p = Profile(348)

    def slope_difference(n):
        return p.slope(p.width(2*n)) - p.slope(p.width(n))

    nd = mp.findroot(slope_difference, (mp.mpf(".1"), mp.mpf(".17")))
    print("Doubling factors at a_s = 348 a0. Last row at the variable-width maximum.")
    print("n, fixed width, variable width")
    for n in [mp.mpf(t) for t in (".02", ".13", ".50", "1", "6.25")] + [nd]:
        frozen = mp.sqrt(2) * p.fixed(2*n)[0] / p.fixed(n)[0]
        variable = mp.sqrt(2) * p.ratio(p.width(2*n)) / p.ratio(p.width(n))
        print(*(mp.nstr(t, 11) for t in (n, frozen, variable)))


def table():
    print("a_s/a0, n1, n_max, max c/c_mf, K_b, M_b/M_mf, M_b for M_mf = 0.99")
    for a in (328, 348, 368):
        print(a, *(mp.nstr(t, 11) for t in Profile(a).landmarks()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tex", action="store_true", help="print TikZ coordinates")
    if parser.parse_args().tex:
        coordinates()
    else:
        table()
        doubling()

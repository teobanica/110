"""Section 8. Enclose each maximum of c/c_mf at the nominal input values."""

from body import R, box


def bounds(w, A, delta, b):
    """Enclose x, c/c_mf and Delta log((c/c_mf)^2) on a width interval."""
    y = delta * w**2
    v = y.exp() / w**4
    d = 1 - v
    s = 1 / (A * w)
    if not (y < 1 and d > R(".02")):
        raise ArithmeticError("Outside the range of the p bound", y, d)
    p = box(".5", "1.5")
    for _ in range(12):
        p = 1 / (1 + s * (b * v * (1 - 2*s) * p / d).log())
    r = s * p
    q = p - 2*r
    h = d * q
    j = 4 - 2*y - (3 + 2*s/(1 - 2*s))*d
    N = j + h*(3 + r)/2
    J = j*(1 - r) + 2*h
    if not (N > 0 and J > 0):
        raise ArithmeticError("Stability check failed", N, J)

    # Delta = d w d/dw. Ld is Delta log L. Df denotes Delta f.
    Ld = (h - r*j)/(1 + r)
    Dd = d * (4 - 2*y) * v
    Ds = -d*s
    Dr = -r*Ld
    Dq = d*p - q*Ld
    Dh = Dd*q + d*Dq
    Dj = -4*y*d - (3 + 2*s/(1 - 2*s))*Dd - 2*d*Ds/(1 - 2*s)**2
    DN = Dj + (Dh*(3 + r) + h*Dr)/2
    DJ = Dj*(1 - r) - j*Dr + 2*Dh
    x = A * w**3 * d * (-y).exp() / ((1 - 2*s) * p**2)
    ratio = (A*r*N/J).sqrt()
    # Delta log x = J/(1+r) > 0, so the last value has the sign of alpha - 1/2.
    return x, ratio, -Ld + DN/N - DJ/J


def check_peak():
    lz = R(".207")
    delta = (R.pi()*lz/3)**2
    b = R(".905") / (R.pi()*R(1).exp())
    scale = 4*R.pi()*lz**2
    radius = R("1e-9")
    print("Certified maxima: a_s/a_0, width center (+/- 1e-9), n_max, max c/c_mf")
    for a, wc, nc, rc in (
        (328, "1.034305401", "5.1063", "0.99224"),
        (348, "1.035648808", "5.1084", "0.99323"),
        (368, "1.036990542", "5.1092", "0.99429"),
    ):
        A = (2*R.pi()).sqrt() * lz / (a * R(".00005291772109"))
        left, right = R(wc) - radius, R(wc) + radius
        if not (bounds(left, A, delta, b)[2] > 0 and bounds(right, A, delta, b)[2] < 0):
            raise ArithmeticError("Peak bracket failed", a)
        x, ratio, _ = bounds(left.union(right), A, delta, b)
        if not (abs(x/scale - R(nc)) < R("5e-5") and abs(ratio - R(rc)) < R("5e-6")):
            raise ArithmeticError("Peak rounding failed", a, x/scale, ratio)
        print(a, wc, nc, rc)


if __name__ == "__main__":
    check_peak()

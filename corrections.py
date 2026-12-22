"""Interval checks for the first inflection with a corrected planar pressure.

Requires python-flint 0.9.0. All tests are numerical inclusions with Arb.
Use t = log u and q = 1/L (denoted r in the paper). The correction inside
the pressure bracket is R(q) = k q + q^2 B(q), with |B^(j)(q)| <= 10 j!
for 0 <= j <= 5. The illustrative comparison fixes B = 0.
"""

from flint import arb, arb_series, ctx


def require(condition, label):
    if not condition:
        raise ArithmeticError(f"Inconclusive interval test: {label}")


def box(left, right):
    return arb(left).union(arb(right))


def inverse_log(u, w, A, b):
    return 1 / (A * w + (b / (w * w * u)).log())


def law(q, k, bound):
    dq = arb_series([0, q[1], q[2], q[3]]) if isinstance(q, arb_series) else arb(0)
    z = box(-bound, bound)
    # Taylor enclosures for B, B' and B''. Each occurrence of z
    # independently bounds a normalized coefficient B^(j)/j!.
    b0 = z + z * dq + z * dq**2 + z * dq**3
    b1 = z + 2 * z * dq + 3 * z * dq**2 + 4 * z * dq**3
    b2 = 2 * z + 6 * z * dq + 12 * z * dq**2 + 20 * z * dq**3
    R = k * q + q * q * b0
    Rp = k + 2 * q * b0 + q * q * b1
    Rpp = 2 * b0 + 4 * q * b1 + q * q * b2
    f = 1 + q * R + q**3 * Rp / 2
    fp = R + q * Rp + (3 * q * q * Rp + q**3 * Rpp) / 2
    a = (1 - q * q * Rp) / f
    ap = (-2 * q * Rp - q * q * Rpp - a * fp) / f
    return f, fp / f, a, ap


def rates(w, u, q, A, delta, k, bound):
    """D w = u q Z and D q = q^2 m, for D = d/dt on the stationary curve."""
    H = A - 2 / w
    ell = delta * w * w
    Gpp = (3 / (w * w * w * w) + (1 - 2 * ell) * (-ell).exp()) / 2
    _, e, a, ap = law(q, k, bound)
    T = a + q * ap
    # h differentiates G' - u H q a/2 with respect to w at fixed u.
    h = Gpp - u * (q * a / (w * w) - H * H * q * q * T / 2)
    Z = H * (a + q * T) / (2 * h)
    m = 1 - H * u * q * Z
    v = e + (1 - q * e) * H * u * Z
    y = u * H * a * Z / 2
    return Z, m, v, y, h


def curvature(w0, u0, q0, A, delta, k, bound):
    """Return C = 2 L^2 V^2 K and D C, regular even as q tends to zero."""
    u = arb_series([u0, u0, u0 / 2, u0 / 6])
    w = arb_series([w0])
    q = arb_series([q0])
    # Determine the two Taylor series by the coefficient recurrences.
    for i in range(3):
        Z, m, _, _, _ = rates(w, u, q, A, delta, k, bound)
        w = arb_series([w[j] for j in range(i + 1)] + [(u * q * Z)[i] / (i + 1)])
        q = arb_series([q[j] for j in range(i + 1)] + [(q * q * m)[i] / (i + 1)])
    Z, m, v, y, h = rates(w, u, q, A, delta, k, bound)
    V = 1 - q + q * q * v
    Y = 1 + q * q * y
    # Divide D V and D Y by q^2 algebraically, before interval evaluation.
    Vt = -m + 2 * q * m * v + v.derivative()
    Yt = 2 * q * m * y + y.derivative()
    T = Yt / Y - Vt / V
    C = 2 * q * m * T + T.derivative() - (1 + q * q * T) * Vt / V
    require(C.prec >= 2, "order of curvature series")
    require(all(p[0] > 0 for p in (h, V, Y, Z, m)), "branch and stability")
    return C[0], C[1]


def at_density(x, A, delta, k, b, bound):
    """Enclose the unique state at x by six substitutions of identities."""
    W = box("1.011", "1.016")
    u = box(".001", ".006")
    for _ in range(6):
        q = inverse_log(u, W, A, b)
        f, _, a, _ = law(q, k, bound)
        u = x * q / f
        W = ((delta * W * W + (1 + W**3 * u * (A - 2 / W) * q * a).log()) / 4).exp()
    q = inverse_log(u, W, A, b)
    C, _ = curvature(W, u, q, A, delta, k, bound)
    return C, u


def check_domain(A, delta, k, b, w, bound):
    q = box(0, ".036")
    umin, umax = arb(".001"), arb(".006")
    require(inverse_log(umin, w, A, b) < arb(".033"), "initial q")
    require(inverse_log(umax, w, A, b) < arb(".036"), "maximum q")
    f, e, a, ap = law(q, k, bound)
    require(f > 0 and a > 0 and a + q * ap > 0, "pressure factors")
    require(1 - q * e > 0 and 1 - q * (1 - q * e) > 0, "density derivatives")
    require(A - 2 / w > 0, "H")
    lo, hi = arb("1.011"), arb("1.016")
    require(lo * (-delta * lo**2).exp() - lo ** (-3) < 0, "lower width")
    require(
        hi * (-delta * hi**2).exp() - hi ** (-3) - umax * (A - 2 / hi) * q * a > 0,
        "upper width",
    )
    h = rates(w, box(0, umax), q, A, delta, k, bound)[-1]
    require(h > 0, "stationary derivative")
    require(umin * f / inverse_log(umin, w, A, b) < arb(".087"), "low density")
    require(umax * f / inverse_log(umax, w, A, b) > arb(".120"), "high density")


def check_family():
    delta, b = box(".046", ".048"), box(".10", ".12")
    w = box("1.011", "1.016")
    bound = 10
    check_domain(box(26, 31), delta, box(0, "2.56"), b, w, bound)
    for i in range(40):
        A = 26 + box(i, i + 1) / 8
        for j in range(2):
            k = box(j, j + 1) * arb("1.28")
            for m in range(6):
                u = box(m, m + 1) / 1000
                q = inverse_log(u, w, A, b) if m else box(0, ".033")
                C, DC = curvature(w, u, q, A, delta, k, bound)
                if m < 2:
                    require(C > arb(".10"), ("positive C", i, j, m))
                else:
                    require(DC < arb("-.44"), ("decreasing C", i, j, m))
            u = arb(".006")
            C, _ = curvature(w, u, inverse_log(u, w, A, b), A, delta, k, bound)
            require(C < arb("-.56"), ("upper endpoint", i, j))
            for x in (".087", ".120"):
                C, u = at_density(arb(x), A, delta, k, b, bound)
                require(arb(".0024") < u < arb(".0042"), ("potential", i, j, x))
                require(
                    C > arb(".046") if x == ".087" else C < arb("-.016"),
                    ("density bracket", i, j, x),
                )
    print("80 parameter boxes, 480 u intervals, 160 density tests passed.")
    print("C > 0.10 up to u = 0.002, D C < -0.44 from 0.002 to 0.006.")
    print("C < -0.56 at u = 0.006, C > 0.046 at x = 0.087, C < -0.016 at x = 0.120.")
    print("0.087 < x1 < 0.120 and 0.0024 < u1 < 0.0042.")


def check_examples():
    length = arb(".207")
    delta = (arb.pi() * length / 3) ** 2
    b = arb(".905") / (arb.pi() * arb(1).exp())
    k_mc = 8 * arb("1.0005") / arb.pi()
    require(
        arb(".046") < delta < arb(".048")
        and arb(".10") < b < arb(".12")
        and 0 < k_mc < arb("2.56"),
        "nominal parameters",
    )
    print("n1 in atoms per square micrometer, each center within 0.00000002")
    print("a_s/a_0    Popov       Mora-Castin (I fixed at 1.0005)")
    for a_s, n0, nk in [
        (328, "0.18094572", "0.18062789"),
        (348, "0.19301134", "0.19263718"),
        (368, "0.20516116", "0.20472495"),
    ]:
        A = (2 * arb.pi()).sqrt() * length / (a_s * arb(".00005291772109"))
        require(26 < A < 31, "nominal A")
        for k, center in ((arb(0), n0), (k_mc, nk)):
            for sign in (-1, 1):
                n = arb(center) + sign * arb(".00000002")
                x = 4 * arb.pi() * length**2 * n
                require(arb(".087") < x < arb(".120"), "nominal density")
                C, _ = at_density(x, A, delta, k, b, bound=0)
                require(sign * C < 0, ("nominal crossing", a_s, center, sign))
        print(f"{a_s:4}      {n0}  {nk}")


def main():
    ctx.prec = 96
    ctx.cap = 4
    check_family()
    check_examples()


if __name__ == "__main__":
    main()

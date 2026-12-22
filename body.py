"""Interval checks for the standing-wave Popov model with d >= 1/50.

Run with Python 3 and python-flint. Width intervals have exactly
representable dyadic endpoints. All inclusions use Arb balls.
"""

from flint import arb as R, ctx
from collections import Counter

ctx.prec = 80


def box(a, b):
    return R(a).union(R(b))


def calc(w, A, delta, b):
    y = w * w * delta
    if y >= 2:
        return 0
    v = y.exp() / w**4
    d = 1 - v
    if d < R("0.02"):
        return 0
    if not d > 0:
        return None
    s = 1 / (A * w)
    # p = Aw/L is in [1/2,3/2] on this part of the branch.
    p = box(".5", "1.5")
    for _ in range(5):
        p = 1 / (1 + s * (b * v * (1 - 2 * s) * p / d).log())
    if not p.is_finite():
        return None
    r = s * p
    q = p - 2 * r
    j = 4 - 2 * y - 3 * d - 2 * s * d / (1 - 2 * s)
    N = j + d * q * (3 + r) / 2
    if N < 0:
        return 0
    J = j * (1 - r) + 2 * d * q
    if not J > 0:
        return None
    # Delta = d w d/dw. D,Y,S are Delta applied to d,y,s.
    D = d * (4 - 2 * y) * v
    Y = 2 * y * d
    S = -d * s
    DD = D * (4 - 2 * y) * (v - d) - 4 * d * d * y * v
    YY = 2 * y * (2 * d * d + D)
    SS = s * (d * d - D)
    P = 3 + 2 * s / (1 - 2 * s)
    DP = 2 * S / (1 - 2 * s) ** 2
    DDP = 2 * SS / (1 - 2 * s) ** 2 + 8 * S**2 / (1 - 2 * s) ** 3
    dj = -2 * Y - P * D - d * DP
    ddj = -2 * YY - P * DD - 2 * D * DP - d * DDP
    # Ld and LL denote Delta log L and Delta^2 log L.
    Ld = (d * q - r * j) / (1 + r)
    dr = -r * Ld
    dq = p * d - q * Ld
    LL = (D * q + d * dq - dr * j - r * dj - Ld * dr) / (1 + r)
    ddr = -dr * Ld - r * LL
    ddq = p * (d - Ld) * d + p * D - dq * Ld - q * LL
    h = d * q
    dh = d * dq + D * q
    ddh = d * ddq + 2 * D * dq + DD * q
    # djJ and ddjJ denote Delta J and Delta^2 J.
    djJ = dj * (1 - r) - j * dr + 2 * dh
    ddjJ = ddj * (1 - r) - 2 * dj * dr - j * ddr + 2 * ddh
    # M=J-N
    M = h * (1 - r) / 2 - r * j
    dM = dh * (1 - r) / 2 - h * dr / 2 - dr * j - r * dj
    ddM = ddh * (1 - r) / 2 - dh * dr - h * ddr / 2 - ddr * j - 2 * dr * dj - r * ddj
    # H=(Delta N)J-N(Delta J) and Z=NJ.
    H = djJ * M - J * dM
    dH = ddjJ * M - J * ddM
    Z = J * N
    dZ = djJ * N + J * (djJ - dM)
    # d log c^2/d log n = 1+(-Ld+H/Z)/W with W=J/(1+r)
    # K is the target curvature times 2 W^2 Z^2.
    K = (-LL * Z**2 + dH * Z - H * dZ) + (Ld * Z - H) * Z * (djJ / J - dr / (1 + r))
    if K < 0 and djJ - dM < 0:
        return 1
    return None


def check_body():
    count = Counter()
    for delta in [box(".046", ".047"), box(".047", ".048")]:
        stack = [(1, 7, 0)]
        while stack:
            a, b, k = stack.pop()
            value = calc(box(a, b), box(26, 31), delta, box(".10", ".12"))
            if value is not None:
                count[value] += 1
                continue
            if k >= 24:
                raise ArithmeticError("Unresolved interval", a, b, k)
            m = (a + b) / 2
            stack.extend([(a, m, k + 1), (m, b, k + 1)])
    print("Certified boxes", count[1], "Excluded boxes", count[0])


if __name__ == "__main__":
    check_body()

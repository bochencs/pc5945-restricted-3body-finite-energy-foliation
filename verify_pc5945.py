"""Integer interval checks for the retrograde linking estimates."""

from math import isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

B = 10**14


class I:
    __slots__ = ("a", "b")

    def __init__(self, a, b=None):
        self.a = a
        self.b = a if b is None else b
        assert self.a <= self.b

    def __repr__(x):
        return "[%.9g,%.9g]" % (x.a / B, x.b / B)

    def __neg__(x):
        return I(-x.b, -x.a)

    def __add__(x, y):
        if type(y) is int:
            return I(x.a + y * B, x.b + y * B)
        return I(x.a + y.a, x.b + y.b)

    __radd__ = __add__

    def __sub__(x, y):
        return x + (-y)

    def __rsub__(x, y):
        return (-x) + y

    def __mul__(x, y):
        if type(y) is int:
            return I(x.a * y, x.b * y) if y >= 0 else I(x.b * y, x.a * y)
        u, v, w, z = x.a * y.a, x.a * y.b, x.b * y.a, x.b * y.b
        return I(min(u, v, w, z) // B, -(-max(u, v, w, z) // B))

    __rmul__ = __mul__

    def inv(x):
        assert x.a > 0, x
        return I(B * B // x.b, -(-B * B // x.a))

    def __truediv__(x, y):
        if type(y) is int:
            assert y > 0
            return I(x.a // y, -(-x.b // y))
        return x * y.inv()

    def __rtruediv__(x, y):
        return x.inv() * y

    def sqrt(x):
        assert x.a >= 0, x
        return I(isqrt(x.a * B), isqrt(x.b * B) + 1)

    def mag(x):
        return I(max(-x.a, x.b))

    def mid(x):
        return I((x.a + x.b) // 2)

    def sq(x):
        y = x * x
        return I(max(0, y.a), y.b)

    def __pow__(x, k):
        assert k >= 0
        if k == 0:
            return I(B)
        if k == 1:
            return x
        if k == 2:
            return x.sq()
        return (x ** (k // 2)).sq() * (x if k % 2 else 1)


def q(n, d=1):
    return I(n * B) / d


def ball(t):
    return I(-t.b, t.b)


def norm(x, y):
    return (x.sq() + y.sq()).sqrt()


def meet(x, y):
    return I(max(x.a, y.a), min(x.b, y.b))


def data(d):
    a = 1 - d
    m = 3 - 3 * d + d * d
    n = 1 + d + d * d
    D = a * a + d**3 * (2 - d)
    k = m / D
    h = a**3 * n / D
    c = 2 * k + 1 + 2 * a * a * n / D
    return k, h, c, n / D


# Mean-value enclosures for the normalization.
def scale(d):
    k, h, c, N = data(d)
    j = d.mid()
    K, H, C, _ = data(j)
    ratio = C**3 / K**2

    def above(i, r):
        return (B - 3 * i) ** 3 * B > r * i * i * (B - i)

    def bisect(r):
        lo, hi = 0, B // 4
        while hi - lo > 1:
            m = (lo + hi) // 2
            if above(m, r):
                lo = m
            else:
                hi = m
        return lo

    assert not above(B // 4, ratio.a)
    l = I(bisect(ratio.b), bisect(ratio.a) + 1)
    assert l.a > B // 16 and l.b < B // 8
    t = K * (1 - 3 * l) / (1 - l) / C
    a = 1 - d
    n = 1 + d + d * d
    D = a * a + d**3 * (2 - d)
    Dp = (-2 * a + d * d * (6 - 4 * d)) / D
    kp = (2 * d - 3) / (3 - 3 * d + d * d) - Dp
    cp = (2 * k * kp + 2 * a * N * (-2 + a * ((1 + 2 * d) / n - Dp))) / c

    def variation(L):
        return (2 * kp - 3 * cp) / (9 / (1 - 3 * L) + 2 / L - 1 / (1 - L))

    dx = d - j
    L = I(B // 16, B // 8)
    for _ in range(3):
        dl = variation(L)
        L = meet(L, l + dl * dx)
        assert L.a > B // 16 and L.b < B // 8
    T = t + dx * k * (1 - 3 * L) / (1 - L) / c * (
        kp - cp - 2 * dl / (1 - 3 * L) / (1 - L)
    )
    hp = -3 * a * a * N + h * ((1 + 2 * d) / n - Dp)
    lam = H * l * l + dx * (hp * L * L + 2 * h * L * dl)
    return L, T, meet(lam, I(0, B)), d * T


PI = I(314159265358979, 314159265358980)


def trig(x):
    c, s = q(1), x
    for j in range(1, 14):
        c = 1 - x * x * c / ((28 - 2 * j) * (27 - 2 * j))
        s = x - x * x * s / ((29 - 2 * j) * (28 - 2 * j))
    return c + I(-2, 2), s + I(-2, 2)


def values(P, v, w, c):
    l, lam, b = P
    S = 1 - l
    R = S / (S - v)
    z = b * R
    D = (1 - 2 * z * c + z * z).sqrt()
    H = (2 * c - z) / (1 + D)
    A = lam * R * R
    T = A * (H * H * (2 + D) / D - 1) / 2
    W = A * (c * H * (1 + D + D * D) - 1) / D**3
    Y = (1 - 2 * S * v + l * l * (R * R - 1) + 2 * T - w * w).sqrt()
    Z = S * v + w * w - 2 * l * l * (R * R - 1) - 2 * T - W
    return R, D, T, W, Y, Z


def jac(P, v, w, c):
    l, lam, b = P
    S = 1 - l
    R, D, T, W, Y, Z = values(P, v, w, c)
    z = b * R
    V = lam * R * R * (3 * (c - z) ** 2 / D**2 - 1) / D**3
    A = S - (l * l * R * R + W) * R / S
    J = (Z - 2 * l) / Y**3
    aa = w / Y * (1 - (S - v) * A / Y**2)
    bb = -(S - v) * (1 + w * w / Y**2) / Y
    cc = 2 * l * R * R / S + (S - (4 * l * l * R * R + 3 * W + V) * R / S) / Y + J * A
    ee = w * (2 / Y + J)
    return aa, bb, cc, ee


# Coefficients of truncated Taylor series
def add(*xs):
    return [sum(v) for v in zip(*xs)]


def mul(x, y):
    return [sum(x[i] * y[j - i] for i in range(j + 1)) for j in range(len(x))]


def times(k, x):
    return [k * v for v in x]


def offset(x, k):
    return [x[0] + k] + x[1:]


def rec(x):
    a = 1 / x[0]
    r = [a]
    for j in range(1, len(x)):
        r.append(-a * sum(x[i] * r[j - i] for i in range(1, j + 1)))
    return r


def root(x):
    r = [x[0].sqrt()]
    a = 1 / (2 * r[0])
    for j in range(1, len(x)):
        r.append(a * (x[j] - sum(r[i] * r[j - i] for i in range(1, j))))
    return r


def jet(P, v, w, c, s, order):
    l, lam, b = P
    S = 1 - l
    cos = [c, -s, -c / 2, s / 6, c / 24]
    u = [v]
    x = [w]
    for j in range(order):
        C = cos[: j + 1]
        R = times(S, rec(offset(times(-1, u), S)))
        rr = mul(R, R)
        z = times(b, R)
        m = add(times(2, C), times(-1, z))
        D = root(offset(times(-1, mul(z, m)), 1))
        H = mul(m, rec(offset(D, 1)))
        a = rec(D)
        T2 = times(lam, mul(rr, offset(mul(mul(H, H), offset(times(2, a), 1)), -1)))
        W = times(
            lam,
            mul(
                mul(rr, mul(a, mul(a, a))),
                offset(mul(mul(C, H), offset(add(D, mul(D, D)), 1)), -1),
            ),
        )
        ww = mul(x, x)
        L = times(l * l, offset(rr, -1))
        Y = root(offset(add(times(-2 * S, u), L, T2, times(-1, ww)), 1))
        Z = add(
            times(S, u),
            ww,
            times(-2, L),
            times(-1, T2),
            times(-1, W),
            times(2 * l, offset(mul(R, Y), -1)),
        )
        iy = rec(Y)
        up = mul(mul(offset(u, -S), x), iy)[j]
        xp = mul(Z, iy)[j]
        u.append(up / (j + 1))
        x.append(xp / (j + 1))
    return u, x


def poly(x, h):
    t = x[-1]
    for y in reversed(x[:-1]):
        t = y + t * h
    return t


guess = [
    957,
    209,
    -540,
    -1282,
    -2005,
    -2684,
    -3288,
    -3772,
    -4086,
    -4184,
    -4036,
    -3646,
    -3062,
    -2367,
    -1663,
    -1039,
    -558,
    -241,
    -71,
    -9,
    0,
]


def steps(n):
    h = PI / n
    for j in range(n):
        c, s = trig(j * h)
        cm, sm = trig(j * h + h / 2)
        yield (
            h,
            c,
            s,
            cm + ball(sm.mag() * h / 2 + h * h / 8),
            sm + ball(cm.mag() * h / 2 + h * h / 8),
        )


# Flow error, variational growth and half-turn shooting test.
def shoot(d, grid):
    l, t, lam, b = scale(d)
    P = l, lam, b
    u = d.mid() * 20
    k = u.a // B
    v = ((u - k) * (guess[k + 1] - guess[k]) + guess[k]) / 10**6
    w = q(0)
    rad = q(0)
    angle = q(0)
    offset0 = q(4, 1000)
    sep = offset0
    mind = q(1)
    for h, c, s, C, H in grid:
        # Tube for the whole family
        Q = ball(rad + sep + q(3, 1000))
        V = v + Q
        W = w + Q
        assert V.mag().b < q(23, 1000).a and W.mag().b < q(23, 1000).a, (d, V, W)
        u1, w1 = jet(P, V, W, C, H, 1)
        assert h.b * norm(u1[1], w1[1]).b < q(3, 1000).a * B, (d, u1, w1)
        R, D, T, M, Y, Z = values(P, V, W, C)
        ghalf = lam * R * R * H * (2 * C - b * R) * (1 + D + D * D) / (1 + D) / D**3
        yp = (1 - 2 * l * R / Y) * W - ghalf / Y
        assert (Y - 1).mag().b < q(31, 1000).a, (d, Y)
        assert norm(w1[1], yp).b < q(55, 1000).a, (d, V, W, w1[1], yp)
        a, b1, c1, e = jac(P, V, W, C)
        r = norm(a - e, b1 + c1) / 2
        ang = (c1 - b1) / 2 + ball(r)
        angle += h * ang
        K = (a + e).mag() / 2 + r
        factor = 1 / (1 - h * K)
        sep = sep * factor
        mind = mind * (1 - h * K)
        U, X = jet(P, v, w, c, s, 3)
        A, D = jet(P, v + ball(q(3, 1000)), w + ball(q(3, 1000)), C, H, 4)
        vn = poly(U + [A[-1]], h)
        wn = poly(X + [D[-1]], h)
        v, w = vn.mid(), wn.mid()
        rad = rad * factor + norm(vn - v, wn - w)
    gap = PI - angle
    return (
        (w.mag() + rad + q(12, 100000)).b < (offset0 * mind * gap * q(4, 5)).a
        and angle.a > q(268, 100).b
        and gap.a > q(68, 1000).b
        and gap.b < B
    )


# Divided differences near the binding, including the limiting radial endpoint.
def inner(P, R):
    l, t, lam, b = P
    S = 1 - l
    U = I(973 * B // 1000, 1027 * B // 1000)
    X = q(23, 1000)
    Y = 1 + ball(q(31, 1000))
    sr = R + U
    pr = R * U
    m = (1 - b * R) * (1 - b * U)
    P0 = lam * (sr - b * pr) / m
    Q0 = 2 * P0 + lam * b * ((sr - b * pr) ** 2 - pr) / m**2
    M = 2 * S * S / U - R * (l * l * sr + 2 * P0)
    A = 4 * l * Y - 3 * l * l * sr + ball(2 * (P0 + Q0))
    E = 4 * l * X + 2 * Q0
    rF = 2 * S * S + R * (
        -S * (1 - 3 * l) + l * l * R * R + 2 * lam * R * R / (1 - b * R)
    )
    assert M.a > 0 and A.a > 0
    rs = (rF * R).sqrt()
    bad = E * (rs + q(1032, 1000) * R)
    # Both sides encode real quantities multiplied by B**3.
    include_loss = rF.b * B**2 > Y.a * Y.a * R.a
    if include_loss:
        bad += A * (rF + 2 * rs * X + R * X * X) / (4 * Y)
    margin = Y - 4 * l * R - q(11, 100) - bad / M
    return margin.a, include_loss


def parameter_box(i):
    return I(i * B // 1024, -(-(i + 1) * B // 1024))


def check_loss_guard():
    p = scale(parameter_box(1023))
    R = I(q(92, 100).a, q(184, 100).b)
    lower, include_loss = inner(p, R)
    assert include_loss is True, "The witness requires the square-completion loss"
    assert lower < 0, "The witness must force a radial split"
    children = [inner(p, child)[0] for child in halves(R)]
    assert min(children) > q(18, 1000).b
    return lower, children


# A successful test returns one lower endpoint per nonempty leaf.
# None requests a radial split, discarding any provisional siblings.
def both(interval, test):
    leaves = []
    for child in halves(interval):
        result = test(child)
        if result is None:
            return None
        leaves.extend(result)
    return leaves


# Axial majorants and separate concavity on a rectangle.
def outer(d, P, R, Y=1 + ball(q(31, 1000)), J=I(0, B)):
    l, t, lam, b = P
    u = t * R
    if u.a > B:
        return []
    u = meet(u, I(0, B))
    k, h, c, N = data(d)
    f = t / l
    D = 1 - d * u
    if D.a > 0:
        Q = (1 - d) / D
        if Q.a > J.b or Q.b < J.a:
            return []
        J = meet(J, Q)
    V = (2 * k / u + 1 + 2 * N * J).sqrt()
    A = 4 * k + 3 * u - 1 + 2 * N * J * (2 * u - 1)
    if D.a > 0:
        exact = 4 * k + 3 * u - 1 + 2 * N * J * (2 * u - (1 - u) / D)
        A = I(max(A.a, exact.a), exact.b)
    s0 = (1 - u) * V / f
    z0 = f * V / A
    L = 2 * u * u * N * J**3 * (3 - 3 * d * u + (d * u) ** 2) / f**2
    G = (2 * L).sqrt() * z0
    if u.b < B and D.a > 0:
        G = I(0, min(G.b, (2 * h * u * u * (2 - d * u) / (D**2 * (1 - u) * A)).b))
    X = q(23, 1000)
    B0 = 4 * l * R
    corners = []
    for s in (q(0), I(s0.b)):
        for z in (q(0), I(z0.b)):
            margin = (
                Y
                - G * X
                + (Y - B0) * s * z
                - norm(s + z * (Y * (Y - B0) + I(0, X.sq().b)), s * G + z * B0 * X)
                - q(11, 100) * z * (s + q(1032, 1000))
            )

            if margin.a <= q(1, 100000).b:
                if Y.b - Y.a > B // 50:
                    return both(Y, lambda T: outer(d, P, R, T, J))
                if J.b - J.a > B // 10 and u.a > B * 9 // 10:
                    return both(J, lambda T: outer(d, P, R, Y, T))
                return None
            corners.append(margin.a)
    return [min(corners)]


def halves(x):
    return (I(x.a, x.mid().b), I(x.mid().a, x.b))


def verify_box(i, grid):
    d = parameter_box(i)
    p = scale(d)
    assert shoot(d, grid), d
    assert p[1].a > q(24, 100).b and p[1].b < q(31, 100).a

    def check(R, test):
        leaves = test(R)
        if leaves is not None:
            return leaves
        assert R.b - R.a > B // 10000, (d, R)
        return both(R, lambda child: check(child, test))

    def inner_test(R):
        lower, _ = inner(p, R)
        return [lower] if lower > q(18, 1000).b else None

    inside = check(I(0, q(184, 100).b), inner_test)
    outside = check(I(q(184, 100).a, q(42, 10).b), lambda r: outer(d, p, r))
    return i, inside, outside


def run(i):
    grid = list(steps(48))
    return [verify_box(j, grid) for j in range(i * 32, (i + 1) * 32)]


def decimal(n):
    whole, fraction = divmod(abs(n), B)
    return ("-" if n < 0 else "") + f"{whole}.{fraction:014d}"


if __name__ == "__main__":
    from multiprocessing import Pool

    lower, children = check_loss_guard()
    print(f"Witness i=1023, R=[0.92,1.84], loss included, lower={decimal(lower)}")
    print("Child lower bounds", *(decimal(m) for m in children))
    with Pool(16) as p:
        boxes = [box for block in p.map(run, range(32)) for box in block]
    assert [box[0] for box in boxes] == list(range(1024))
    for index, label in ((1, "Inner leaves"), (2, "Outer rectangles")):
        count = sum(len(box[index]) for box in boxes)
        lower, i = min((min(box[index]), box[0]) for box in boxes)
        print(f"{label} {count}, minimum lower bound {decimal(lower)} at i={i}")
    print("PASS on all 1024 parameter intervals for shooting and both winding bounds")

#!/usr/bin/env python3
"""Finite consistency tests for the accompanying paper. No third-party modules or network.

This does not test QUE on any manifold. Analytic estimates and limits require proof.
"""

import cmath
import itertools
import math
import random
import sys
from collections import Counter

counts = Counter()
rng = random.Random(120297)


def check(group, condition, witness=None):
    if not condition:
        raise AssertionError((group, witness))
    counts[group] += 1


def close(group, actual, expected, tol=2e-10):
    scale = max(1.0, abs(actual), abs(expected))
    check(group, abs(actual - expected) <= tol * scale, (actual, expected, tol))


def mm(A, B):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*B)]
            for row in A]


def power(A, n):
    B = [[int(i == j) for j in range(len(A))] for i in range(len(A))]
    for _ in range(n):
        B = mm(A, B)
    return B


def jacobi_block(curvature, duration):
    if not curvature:
        return [[1, duration], [0, 1]]
    a = math.sqrt(abs(curvature))
    cosine, sine = ((math.cos, math.sin) if curvature > 0
                    else (math.cosh, math.sinh))
    x, y = cosine(a * duration), sine(a * duration) / a
    return [[x, y], [-curvature * y, x]]


def geometry():
    # Hyperbolic monodromy with a negative terminal sphere shape.
    block = mm(jacobi_block(4, 0.25),
               mm(jacobi_block(0, 0.25), jacobi_block(-1, 2)))
    tr = block[0][0] + block[1][1]
    check("mixed curvature", tr > 2, block)
    lam = (tr + math.sqrt(tr * tr - 4)) / 2
    for k in range(1, 25):
        B = power(block, k)
        close("Jacobi Floquet factors", B[0][1],
              block[0][1] * (lam**k - lam**(-k)) / (lam - 1 / lam))
        check("mixed curvature", B[0][1] > 0 and B[1][1] < 0, B)
        for m in range(1, k + 1):
            ratio = power(block, m)[0][1] / B[0][1]
            check("whole-interval inverse", ratio <= lam**(m-k) * (1 + 1e-11))

    # Wronskian reversal for noncommuting two-dimensional symmetric kicks.
    def kick(K):
        a, b, d = K
        return [[1, 0, 0, 0], [0, 1, 0, 0],
                [a, b, 1, 0], [b, d, 0, 1]]

    def drift(t):
        return [[1, 0, t, 0], [0, 1, 0, t],
                [0, 0, 1, 0], [0, 0, 0, 1]]

    for _ in range(100):
        seq = []
        for _ in range(7):
            seq += [drift(rng.random()), kick([rng.uniform(-1, 1) for _ in range(3)])]
        forward = backward = power(seq[0], 0)
        for f, b in zip(seq, reversed(seq)):
            forward, backward = mm(f, forward), mm(b, backward)
        for i, j in itertools.product(range(2), repeat=2):
            close("Wronskian reversal", forward[i][2 + j], backward[j][2 + i])


def cusps():
    # Model hyperbolic horoball with both endpoints at height 1.
    for n in (1, 2, 3):
        for k in range(1, 51):
            dist = 2 * math.asinh(float(k) / 2)
            height = 0.5 * math.log1p(k * k / 4)
            ratio = math.exp(-n * dist / 2 + n * height)
            check("horospherical weight", 2**(-n) - 1e-12 <= ratio <= 1 + 1e-12)
    for n in (1, 2):
        for j in range(6):
            R = 2**j
            total = 0.0
            for pt in itertools.product(range(-2 * R, 2 * R + 1), repeat=n):
                s = math.sqrt(sum(x*x for x in pt))
                if R <= s < 2 * R:
                    total += math.exp(-n * math.asinh(s / 2))
            check("dyadic parabolic sum", 0.2 < total < 10, (j, total))

    # Relation between the run cost and a per-length epsilon loss.
    for eps in (0.5, 0.1, 0.025, 0.01):
        for r in range(1000):
            check("return cost", (1 + 2*r)*math.exp(-eps*r) <= 2 / eps)
        q = math.exp(-eps)
        A = 3 / (1 - q)
        L = math.ceil(40 / eps)
        B = 3 * q**L * ((L + 1)/(1 - q) + q/(1 - q)**2)
        check("speed taper bins", A*B < 0.5, (eps, A, B))
        close("speed taper bins", sum(A*(A*B)**k for k in range(100)), A/(1-A*B))

    # Radial conjugation including the zero-order term, not just a scaling check.
    for n in (1, 2, 4):
        for j in (4, 8, 12, 18):
            h, L = math.exp(-j), j*j
            for k in range(1, 20):
                t = k / 20
                f = t**3*(1-t)**3
                df = 3*t*t*(1-t)**3 - 3*t**3*(1-t)**2
                ddf = 6*t*(1-t)**3 - 18*t*t*(1-t)**2 + 6*t**3*(1-t)
                a = n/2 + 1j/h
                direct = -h*h*((a*a-n*a)*f + (2*a-n)*df/L + ddf/(L*L)) - f
                reduced = h*h*n*n*f/4 - 2j*h*df/L - h*h*ddf/L**2
                close("radial residual", direct, reduced, 1e-14)
    for d in (2, 3, 6):
        for j in range(3, 25):
            h = math.exp(-j)
            close("thin part rank", (j*j+1)/h * h**d, (j*j+1)*math.exp(-(d-1)*j))


def moments_and_coding():
    # Mixed repeated-block records. Letters belong to hyperedges (cliques).
    # Sum products directly and compare to the squared-weight costs in (12).
    for vertices, groups in [
        (4, [(0, 1), (1, 2), (2, 3), (0, 3)]),
        (4, [(0, 1, 2), (1, 2, 3), (0, 3)]),
        (6, [(0, 2), (1, 3, 5), (2, 4), (0, 1, 4, 5)]),
    ]:
        incident = [[k for k, edge in enumerate(groups) if i in edge]
                    for i in range(vertices)]
        for _ in range(24):
            a = [{w: rng.random()**3 for w in itertools.product(range(3), repeat=len(E))}
                 for E in incident]
            cost = math.prod(sum(x*x for x in table.values())**0.5 for table in a)
            weighted = []
            for vals in itertools.product(range(3), repeat=len(groups)):
                words = [tuple(vals[k] for k in E) for E in incident]
                weight = math.prod(table[w] for table, w in zip(a, words))
                weighted.append((words, weight))
            lhs = math.fsum(x[1] for x in weighted)
            check("covered tuples", lhs <= cost*(1 + 1e-12), (lhs, cost))

            def entropy(seq):
                return -sum((x/lhs)*math.log(x/lhs) for x in seq if x)
            joint = entropy([x[1] for x in weighted])
            marginal = 0
            for i in range(vertices):
                table = Counter()
                for words, w in weighted:
                    table[words[i]] += w
                marginal += entropy(table.values())
            check("two chain orders", 2*joint <= marginal + 1e-11)

    for n in range(2, 37):
        a = [rng.random()*3 for _ in range(n)]
        P = [math.exp(-5*rng.random()) for _ in range(n)]
        edges = [(i, j) for i in range(n) for j in range(i+1) if rng.random() < 0.3]
        edges += [(j, i) for i, j in edges if i != j]
        D = max(sum(P[j] for i, j in edges if i == k) for k in range(n))
        check("weighted neighbors", sum(a[i]*a[j] for i, j in edges) <=
              D*sum(x*x/y for x, y in zip(a, P)) + 1e-9)

    for _ in range(60):
        # Finite-memory coding with independent samples and overlapping windows.
        N, memory = 6, 2
        views = [rng.uniform(.01, .99) for _ in range(N + memory)]
        p = {s: rng.uniform(.01, .99)
             for s in itertools.product(range(2), repeat=memory)}
        p[(1, 1)] = .985
        price_sums = Counter()
        log_average, exp_average = 0., 0.
        for symbols in itertools.product(range(2), repeat=N+memory):
            w = math.prod(t if b else 1-t for b,t in zip(symbols, views))
            price = 1.
            for j in range(N):
                q = p[symbols[j:j+memory]]
                price *= q if symbols[j+memory] else 1-q
            price_sums[symbols[:memory]] += price
            log_average += w * math.log(price)
            exp_average += w * price
        for v in price_sums.values():
            close("chain prices", v, 1)
        check("chain Jensen", math.exp(log_average) <= exp_average + 1e-12)

    for _ in range(200):
        I = rng.uniform(-50, 50)
        check("speed taper sign", math.exp(rng.random()*I) <= 1+math.exp(I))
        # Summing interposed chart partitions, with a differentiated factor.
        cuts = [[rng.random() for _ in range(3)] for _ in range(4)]
        cuts = [[x/sum(t) for x in t] for t in cuts]
        idx = rng.randrange(4)
        val = sum(math.prod(cuts[i][w[i]] for i in range(4) if i != idx)
                  for w in itertools.product(range(3), repeat=4))
        close("chart junctions", val, 3)

    for K in (1, 5, 40):
        for p in (1, 4, 19):
            rate = 4*K*p + p
            k = rate + 20
            j = (100 * k)**3
            check("parts and lift rates", rate*j-k*j+2*k*(j**(2/3)+j**(1/3)) < -10*j)
    for eps in (.1, .2, .375, .5):
        p = math.floor(4/eps)+1
        check("frequency and time cells", 2 - p*eps < -2)


def vector_dot(u, v):
    return sum(x.conjugate()*y for x,y in zip(u,v))


def shift_compression():
    # A nonunitary nilpotent weighted shift and its defect-space isometry.
    for N in (2, 4, 9, 15):
        w = [rng.random() for _ in range(N-1)]
        def shift(x):
            return [a*b for a,b in zip(w,x[1:])] + [0j]
        diag = [1] + [math.sqrt(1-a*a) for a in w]
        def dilation(x):
            out = []
            for _ in range(N):
                out.append([z*a for z,a in zip(x,diag)])
                x = shift(x)
            return out
        for _ in range(12):
            x = [complex(rng.random(),rng.random()) for _ in range(N)]
            D = dilation(x)
            close("defect isometry", sum(vector_dot(u,u) for u in D), vector_dot(x,x))
            for i in range(N):
                for z,t in zip(dilation(shift(x))[i], (D[1:]+[[0j]*N])[i]):
                    close("shift intertwiner", z, t)
            delta, decay = 2/N, 1.7
            lhs = 0.
            y = x
            for i in range(N):
                lhs += delta*math.exp(-i*delta*decay)*vector_dot(x,y).real
                y = shift(y)
            rhs = sum(delta*math.exp(-abs(i-j)*delta*decay)*vector_dot(D[i],D[j]).real
                      * (1 if i == j else .5) for i in range(N) for j in range(N))
            close("real resolvent sum", lhs, rhs)


def profile(k):
    a = k*math.tan(k/2)
    I = .5 + math.sin(k)/(2*k)
    O = math.cos(k/2)**2/a
    b2 = (k*k*(1-I)+a*a*O)/(I+O)
    return a, b2, I/(I+O)


def concentration(b):
    """Evaluate F(b) by monotone inversion of (19)."""
    if b < 0 or not math.isfinite(b):
        raise ValueError("The derivative budget must be finite and nonnegative")
    if b >= math.pi:
        return 1.
    if b < 1e-10:
        return b
    lo, hi = 0., math.pi
    for _ in range(80):
        k = (lo + hi) / 2
        if profile(k)[1] < b*b:
            lo = k
        else:
            hi = k
    return profile((lo + hi) / 2)[2]


def curve():
    data = []
    last = 0.
    for i in range(1,200):
        k = math.pi*i/200
        a,b2,F = profile(k)
        b = math.sqrt(b2)
        check("profile monotonicity", last < b < math.pi)
        last = b
        close("tangent identity", F, (b2+a*a)/(k*k+a*a))
        check("two-sided profile", -math.expm1(-b)-1e-13 <= F <= min(b,1)+1e-13)
        close("matching derivative", k*math.sin(k/2), a*math.cos(k/2))
        close("curve inversion", concentration(b), F)
        data.append((k,a,b2,F))
    for i,(k,a,_,_) in enumerate(data):
        for j,(_,_,x,y) in enumerate(data):
            if i != j:
                check("strict supporting lines", y < (x+a*a)/(k*k+a*a), (i,j))
        check("Dirichlet endpoint", 1 < (math.pi**2+a*a)/(k*k+a*a))
    # Integrate the Green eigenfunction equation without its closed antiderivative.
    for k in (.1, .7, 1.4, 2.1, 2.8):
        a,_,_ = profile(k)
        for i in range(-5,6):
            s = i/10
            m = 6000
            got = math.fsum(math.cos(k*((r+.5)/m-.5))*math.exp(-a*abs(s-((r+.5)/m-.5)))
                            for r in range(m))/(2*a*m)
            close("Green quadrature", got, math.cos(k*s)/(k*k+a*a), 3e-8)
    for d in range(2,13):
        for a0 in (.25,1.,2.):
            for b0 in (a0,2*a0,5*a0):
                n = d-1
                L = max(1.,b0)
                M = ((2*d-1)*L+2+n*b0+2)/2
                K = math.ceil(4*(d+3)/(n*a0))
                sigma = n*a0/(8*M*K)
                ratio = 1-n*sigma/(2*n*a0)
                close("companion width substitution",ratio,1-n/(16*M*K))
                check("companion improvement", ratio > 5/8)
    for kappa in (1, 1.5, 2, 4):
        for b in (.001, .01, .1, .5, 1., 2., math.pi):
            r = b/(2*kappa)
            lower = concentration(r)-min(1.,kappa*b)*(r/b)**2
            check("unequal exponents", 0 < lower <= concentration(kappa*b))


def extremizers_and_intersections():
    # The common Fourier normalization cancels. Include removable singularities.
    def half_sinc(t):
        return math.sin(t/2)/t if t else .5

    def bisect(lo, hi, positive):
        for _ in range(64):
            mid = (lo+hi)/2
            if positive(mid):
                lo = mid
            else:
                hi = mid
        return (lo+hi)/2

    for k in (.07, .5, 1.3, 2.4, 3.08):
        a, _, _ = profile(k)
        for xi in (0., k, -k, .08, -.4, 3., -12., 42.):
            inside = half_sinc(xi-k) + half_sinc(xi+k)
            outside = (2*math.cos(k/2)*(a*math.cos(xi/2)-xi*math.sin(xi/2))
                       / (a*a+xi*xi))
            close("profile Fourier equation", (xi*xi+a*a)*(inside+outside),
                  (k*k+a*a)*inside)

    for b in (.02, .16, .5, 1., 2., 2.9):
        a = profile(b)[0]
        close("fixed metric lower bound", a*a/(b*b+a*a), math.sin(b/2)**2)
        end = bisect(b, math.pi, lambda t: profile(t)[1] < b*b)
        for kappa in (1.000001, 1.1, 1.5, 2., 5.):
            def upper(x):
                return concentration(kappa*math.sqrt(x))

            target = upper(b*b)

            def above(t):
                a = profile(t)[0]
                return (b*b+a*a)/(t*t+a*a) > target

            k = bisect(b, end, above)
            a, contact, mass = profile(k)

            def line(x):
                return (x+a*a)/(k*k+a*a)

            close("right intersection", line(b*b), target)
            check("contact separation", 0 < contact < b*b and mass < upper(contact))
            left = bisect(0., contact, lambda x: line(x) > upper(x))
            close("left intersection", line(left), upper(left))
            check("mass bracket", 0 < left < contact and 0 < line(left) < mass < target)
            for scale in (1.01, 1.3, 2., 10., 100.):
                x = scale*b*b
                check("high center majorant", line(x) >= upper(x)-1e-12)


def poisson_filter():
    # For a symmetric pair at +/-d with 3d^2 <= b^2 the maximum is at 0:
    # clearing positive denominators gives s^2 (s^2 + b^2 - 3d^2) >= 0.
    for b in (.015, .08, .5, 1., math.pi/2, 2., 3., 8.):
        lo, hi = 0., math.pi
        for _ in range(70):
            mid = (lo+hi)/2
            if mid*math.tan(mid/2) < b:
                lo = mid
            else:
                hi = mid
        k = (lo+hi)/2
        q = b*b/(b*b+k*k)
        close("Poisson eigenvalue", q, math.sin(k/2)**2)
        check("fixed metric comparison", q < concentration(b)+1e-12)
        if b != math.pi/2:
            check("lower bounds cross", (q > math.sin(min(b, math.pi)/2)**2)
                  == (b < math.pi/2))
        else:
            close("lower bounds cross", q, .5)
        spectrum = [(0., .10), (.24*b, .15), (-.24*b, .15),
                    (.55*b, .30), (-.55*b, .30)]

        def Q(t, s):
            return sum(p*t*t/(t*t+(x-s)**2) for x,p in spectrum)

        val = Q(b, 0.)
        for j in range(-12, 13):
            check("Poisson center", Q(b, b*j/4) <= val+1e-14)
        weights = [(x, p/(1+(x/b)**2)**2) for x,p in spectrum]
        R = sum(w for x,w in weights)
        h = b*1e-5
        diff = (Q(b+h, 0.)/(b+h) - Q(b-h, 0.)/(b-h))/(2*h)
        close("Poisson derivative", b*b*diff, val-2*R, 5e-9)
        cost = sum(x*x*w for x,w in weights)/R
        close("filtered variance", cost, b*b*(val-R)/R)
        check("filter overlap and cost", cost <= b*b and val <= val*val/R <= 1.)


def spectral_centers():
    # Exact discrete Fourier comparison for profile and its spectral derivative.
    # Frequencies are periodic in this finite model, so center differences wrap.
    for N in (9, 15, 23):
        half = N//2
        f = [complex(rng.random(), rng.random()) for _ in range(N)]
        amps = [complex(rng.random(), rng.random()) for _ in range(N)]
        norm = math.sqrt(sum(abs(x)**2 for x in amps))
        amps = [x/norm for x in amps]
        osc = lambda k,j: cmath.exp(2j*math.pi*k*j/N)
        fourier = [sum(z*osc(k,j) for j,z in enumerate(f))/math.sqrt(N) for k in range(N)]
        wrap = lambda k: (k+half) % N - half
        df = [sum(-1j*wrap(k)*z*osc(-k,j)
                  for k,z in enumerate(fourier))/math.sqrt(N) for j in range(N)]
        masses = residual = overlap = 0.
        test = [complex(rng.random(),rng.random()) for _ in range(N)]
        for E in range(N):
            v = [z*fourier[(E-k) % N] for k,z in enumerate(amps)]
            masses += vector_dot(v,v).real
            residual += sum(abs(z*wrap(k-E))**2 for k,z in enumerate(v))
            overlap += abs(vector_dot(test,v))**2
        close("center Plancherel", masses, vector_dot(f,f))
        close("center derivative", residual, vector_dot(df,df))
        time_avg = sum(abs(z*vector_dot(test,[a*osc(-k,j)
                               for k,a in enumerate(amps)]))**2 for j,z in enumerate(f))
        close("observable average", overlap, time_avg)
    for _ in range(100):
        h, E = math.exp(-rng.uniform(3,90)), rng.uniform(.9,1.1)
        err = h/math.log(1/h)*rng.random()
        h2 = h/math.sqrt(E)
        new_width = math.log(1/h2)*(err/E)/h2
        close("energy recentering", new_width,
              math.log(1/h)*err/h * (1+math.log(E)/(2*math.log(1/h)))/math.sqrt(E))


def main():
    geometry()
    cusps()
    moments_and_coding()
    shift_compression()
    curve()
    extremizers_and_intersections()
    poisson_filter()
    spectral_centers()
    print("Finite checks only. No analytic theorem is certified.")
    for key in sorted(counts):
        print(f"{key:<32} {counts[key]:>6}")
    print(f"PASS  {sum(counts.values()):,} checks in {len(counts)} groups")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        main()
    elif len(sys.argv) == 3 and sys.argv[1] == "--surface":
        ratio = float(sys.argv[2])
        print(f"c/chi = {ratio:.12g}   F(c/(2 chi)) = {concentration(ratio/2):.12g}")
    else:
        raise SystemExit("usage  python3 verify.py [--surface C_OVER_CHI]")


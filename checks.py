"""Reproduce the scalar and finite-dimensional checks using Python 3.

The tests compare explicit formulas and finite-dimensional examples.
The proofs of the operator estimates are in the accompanying article.
"""

from math import exp, expm1, lgamma, log, log1p, pi, sinh, sqrt, tan
from typing import NamedTuple


class Saddle(NamedTuple):
    z: float
    w: float
    Q: float
    phi: float
    u: float
    m: float
    A: float
    P11: float
    P12: float
    P22: float
    corr: float


def saddle(p, b):
    """Use the positive root of the stationarity equation, including b = 0."""
    v = (p - 1) * (1 + b*b)
    z = 2*b / (v + sqrt(v*v + 4*(2*p - 1)*b*b))
    w = (b + z) / (1 + b*z)
    Q = 1 + w*w - 2*w*z
    phi = log1p(b*b + 2*b*z)/(2*p) + (1 - 1/p)*log1p(-z*z)/2
    u = log(Q)/2 - log1p(b*w)
    m = b*(b + z)/(1 + b*b + 2*b*z)
    A = 1/sqrt((1 - z*z)*(1 - (2*p - 1)*z*z))
    P11 = (1 - z*z)/(p*Q*Q)
    P12 = -(1 - w*w)/(p*Q*Q)
    P22 = (1 + z*z)/(1 - z*z)**2 - 2*w*w/(p*Q*Q)
    corr = (1 - (2*p - 1)**2*z*z)/(p*(1 - (2*p - 1)*z*z))
    return Saddle(z, w, Q, phi, u, m, A, P11, P12, P22, corr)


def gaussian(x):
    return exp(-x*x/2)/sqrt(2*pi)


def integrate(f, lo, hi, n=4000):
    step = (hi - lo)/n
    return sum(f(lo + (i + 0.5)*step) for i in range(n))*step


def check_saddles():
    worst = 0
    for p in [1.005, 1.05, 1.2, 1.5, 1.999, 2, 2.001, 3, 5, 20, 100]:
        for b in [0, 1e-5, .01, .1, .5, .999, 1, 1.001, 2, 10, 100]:
            s = saddle(p, b)
            z, w, m = s.z, s.w, s.m
            assert 0 <= z <= 1/(2*p - 1) + 1e-12
            assert abs(.5*log1p(-z*z) - s.u/p - s.phi) < 2e-12
            assert abs(s.A - (1 - z*z)**(-1.5)/sqrt(s.P22)) < 1e-9
            assert abs(s.corr - s.P12**2/(s.P11*s.P22)) < 1e-10
            assert s.P11 > 0 and s.P22 > 0 and s.P11*s.P22 > s.P12**2
            assert abs((1 - m)*(p - m)*b*b - m*(p - 1 + m)) < 1e-8

            # Differentiate the angular exponent numerically, keeping b fixed.
            if p >= 1.2 and b <= 10:
                h = .00005

                def X(x, y):
                    return .5*log1p(-y*y) - (.5*log(1 + x*x - 2*x*y) - log1p(b*x))/p

                estimated = (
                    (2*X(w, z) - X(w+h, z) - X(w-h, z))/h**2,
                    -(X(w+h, z+h) - X(w+h, z-h) - X(w-h, z+h) + X(w-h, z-h))/(4*h*h),
                    (2*X(w, z) - X(w, z+h) - X(w, z-h))/h**2,
                )
                exact = (s.P11, s.P12, s.P22)
                worst = max(worst, max(abs(x-y) for x, y in zip(estimated, exact)))
    assert worst < 1e-5
    print(f"121 saddle cases. Largest absolute Hessian error on the test subset: {worst:.3e}")


def check_diameter():
    d = 100000
    worst = 0
    for p in [1.1, 1.2, 1.5, 1.999, 2, 2.5, 4, 10, 100]:
        a = 1 - 1/p
        s = saddle(p, 1)
        # The surface measure factors cancel one of the gamma functions.
        exact = ((d-1)*log(2) - log(a) + lgamma(d/2) - log(pi)/2
                 + lgamma((a*d+1)/2) - lgamma((a+1)*d/2))
        factor = sqrt((1+a)/2)/a
        assert abs(s.A/(1 - s.m/p) - factor) < 1e-11
        worst = max(worst, abs(exp(exact - d*s.phi)/factor - 1))
    assert worst < .0002
    print(f"Diameter-ball beta integral at d=100000. Largest relative error: {worst:.3e}")


def coefficients(p, b, eps):
    """Compute the two drift derivatives by symmetric finite differences."""
    s = saddle(p, b)
    above, below = saddle(p, b+eps), saddle(p, b-eps)
    chi = s.w + b*(above.w - below.w)/(2*eps)
    H = s.P12/sqrt(s.P22)
    k = s.P11 - H*H
    width = s.w/(s.Q*sqrt(s.P22))
    j = H*chi - b*(above.u - below.u)/(2*eps)/width
    return chi, H, k, width, j


def check_exponential():
    d = 5000
    worst = 0
    for p in [1.2, 1.5, 2, 4]:
        for alpha in [.05, .5, 1]:
            # Bisection in the radial variable.
            lo, hi = 1 - 1/p, 1.
            for _ in range(65):
                x = (lo + hi)/2
                m = saddle(p, alpha/x).m
                if 1 - x - m/p > 0:
                    lo = x
                else:
                    hi = x
            r = (lo + hi)/2
            b = alpha/r
            s = saddle(p, b)
            m = s.m
            dot = 2/(1/m + 1/(p-1+m) + 1/(1-m) + 1/(p-m))
            tau = 1/sqrt(1 - (m + dot)/p)
            psi = s.phi + log(r) + 1 - r
            rate = sqrt(d*(d+1))

            def density(t):
                rad = r*(1 + t/sqrt(d))
                return exp(d*log(rate) - lgamma(d) + (d-1)*log(rad) - rate*rad
                           + d*(saddle(p, alpha/rad).phi - psi))*r/sqrt(d)

            ratio = integrate(density, -10*tau, 10*tau)/(exp((1-r)/2)*tau)
            worst = max(worst, abs(ratio - 1))

            # Integrate the mixture directly and compare with square completion.
            chi, H, k, _, j = coefficients(p, b, 1e-6)
            D = 1 + k*chi*chi*tau*tau
            h = H - j*k*chi*tau*tau/D
            sigma = sqrt(1 + j*j*tau*tau/D)
            for y, delta in [(-.3, 0), (.6, -1.2)]:
                def model(x):
                    return (exp(-k*(delta + chi*x*tau)**2/2)
                            * gaussian(y - H*delta - j*x*tau)*gaussian(x))

                direct = integrate(model, -11., 11.)
                explicit = exp(-k*delta**2/(2*D))*gaussian((y-h*delta)/sigma)/(sigma*sqrt(D))
                assert abs(direct - explicit) < 1e-10
    assert worst < .001
    print(f"12 exponential tilt tests at d=5000. Largest relative error: {worst:.3e}")
    print("24 Gaussian mixture integrals agree with square completion to 1e-10.")


def sphere_constants():
    """Recover the angular normalization independently by a dimension recurrence."""
    k = 1/pi
    result = {}
    for d in range(2, 1000001, 2):
        if d in (1000, 10000, 100000, 1000000):
            result[d] = k
        k *= d/(d-1)
    return result


def check_moving_density(constants):
    print("Relative errors in the finite-dimensional moving density.")
    print("The columns use d=1000, 10000, 100000, 1000000.")
    tests = [(1.3, .35, .63, .8, -.3), (2, 1, -.7, -.6, .4), (3, 1.25, .63, .8, -.3)]
    for p, b, delta, T, Y in tests:
        s = saddle(p, b)
        chi, H, k, width, j = coefficients(p, b, 1e-5)
        limit = s.A*exp(-k*(delta+chi*T)**2/2)*gaussian(Y-H*delta-j*T)
        errors = []
        for d, kd in constants.items():
            beta = b/(1 + T/sqrt(d))
            w = (s.w + delta/sqrt(d))*(1 + T/sqrt(d))
            sigma = width/sqrt(d)
            u = s.u + sigma*Y
            Q = (1 + beta*w)**2*exp(2*u)
            z = (1 + w*w - Q)/(2*w)
            logged = (log(kd) + (d-3)*log1p(-z*z)/2
                      - d*(u/p + saddle(p, beta).phi) + log(Q*sigma/w))
            errors.append(abs(exp(logged)/limit - 1))
        assert errors[-1] < .002
        assert all(x > y for x, y in zip(errors, errors[1:]))
        print(f"p={p:g}, b={b:g}: " + "  ".join(f"{x:.6f}" for x in errors))


def check_critical_and_endpoints(constants):
    # The weight exp(-ty/p) cancels in the relative error. Keep the exact
    # finite-dimensional Jacobian Q in the numerator.
    d = 1000000
    worst = 0
    for t in [1e-6, .1, 1.2, 2.5]:
        for h in [-2, -.1, 0, 1]:
            for y in [-2, 0, 1]:
                Q = (1+h*t/d)**2*exp(2*t*y/d)
                Z = t/2 - h - h*h*t/(2*d) - d*(1+h*t/d)**2*expm1(2*t*y/d)/(2*t)
                exact = constants[d]/sqrt(d)*exp((d-3)/2*log1p(-Z*Z/d))*Q
                worst = max(worst, abs(exact/gaussian(y-t/2+h)-1))
    assert worst < .001
    print(f"48 critical density tests at d=1000000. Largest relative error: {worst:.3e}")

    # In the exceptional case d=p=2 this truncated angular integral
    # grows by 2 log(10) each time the lower cutoff is divided by ten.
    cutoffs = [10**(-i) for i in range(3, 9)]
    masses = [2*log(tan(1/4)/tan(cutoff/4)) for cutoff in cutoffs]
    assert max(abs(y-x-2*log(10)) for x, y in zip(masses, masses[1:])) < 1e-6
    print("The d=p=2 truncated angular integral has the predicted logarithmic increments.")


def check_cube():
    b = 1e-5
    worst = 0
    for p in [1.2, 1.5, 2, 2.5, 4, 10]:
        lam = 3*b/(p-1)

        def center(x):
            return -(expm1(-lam*(1-x)) + expm1(-lam*(1+x)))/(2*lam)

        # The outer tails of the interval average have exact exponential decay.
        ratio = (exp(-p*lam)*(sinh(lam)/lam)**p
                 + p*lam*(integrate(lambda x: center(x)**p, 0, 1) + b*center(0)**p))
        worst = max(worst, abs(log(ratio)/p/(3*b*b/(2*(p-1))) - 1))
    assert worst < .001
    print(f"6 small-aperture cube tests at b=1e-5. Largest relative error: {worst:.3e}")
    for i in range(1, 10001):
        p = 1 + i/1000
        sphere = exp(p*saddle(p, 1).phi)
        trial = 1 + 2/(p+1) if p <= 2.5 else exp(-1/6)*(1 + sqrt(2/pi))
        assert sphere < trial < 2
    print("10000 strict comparisons of the cube lower tests with the ball base passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    check_saddles()
    check_diameter()
    check_exponential()
    data = sphere_constants()
    check_moving_density(data)
    check_critical_and_endpoints(data)
    check_cube()

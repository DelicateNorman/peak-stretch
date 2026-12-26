"""Check factors of two and the divergence-free phase correction."""

from sympy import (
    Matrix,
    diff,
    expand,
    symbols,
    simplify,
    I,
    cos,
    sin,
    Rational,
    log,
    integrate,
    pi,
)

x, y = symbols("x y", real=True)


def bar(z):
    return (z.diff(x) + I * z.diff(y)) / 2


def zed(z):
    return (z.diff(x) - I * z.diff(y)) / 2


def components(t):
    return Matrix(t.as_real_imag())


def div(v):
    return v[0].diff(x) + v[1].diff(y)


phi = x * y**2 + x**2 - y
psi = x**3 * y + y**3 - x
q = phi + I * psi
lap = diff(q, x, 2) + diff(q, y, 2)
assert expand(lap - 4 * bar(zed(q))) == 0
a = zed(q)
U = Matrix([phi, psi]).jacobian([x, y])
assert simplify(2 * a.as_real_imag()[0] - U.trace()) == 0
assert simplify(div(components(I * bar(phi)))) == 0
assert simplify(div(components(bar(phi)))) != 0
# The first-order residual of the linear term vanishes if a is
# tangent at a unit complex number even for nonconstant phase.
r, angle = symbols("r angle", real=True)
normal = x * x - y * y
phase = x**3 + x * y + y * y
R = cos(angle) + I * sin(angle)
C = R * (1 + I * r * phase + r * r * normal)
rem = expand(R.conjugate() * bar(C) - I * r * bar(phase))
assert simplify(rem.coeff(r, 1)) == 0
assert simplify(rem.subs(r, 0)) == 0
assert simplify(rem.coeff(r, 2) - bar(normal)) == 0
print(
    "Wirtinger scaling, phase divergence, linear cancellation and omitted rotation control: PASS"
)
# Radial example rho=(2/pi)(1-r^2) on the unit disk.
G = (-log(r) - Rational(3, 4) + r**2 - r**4 / 4) / (2 * pi)
assert simplify(G.diff(r, 2) + G.diff(r) / r - 2 * (1 - r**2) / pi) == 0
assert (2 * pi * r * G.diff(r)).limit(r, 0) == -1
assert G.subs(r, 1) == 0 and G.diff(r).subs(r, 1) == 0
assert integrate(2 * pi * r * G, (r, 0, 1)) == Rational(1, 12)
print("test kernel delta sign, Laplacian and mass: PASS")

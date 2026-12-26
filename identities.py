"""Exact local identities used by the recovery argument. Requires SymPy."""

from sympy import Matrix, symbols, simplify, expand


def cof(A):
    a, b, c, d = list(A)
    return Matrix([[d, -c], [-b, a]])


def need(q):
    if expand(q) != 0:
        raise ArithmeticError(q)


x, y, z, w = symbols("x y z w")
A = Matrix(2, 2, symbols("a:4"))
B = Matrix(2, 2, symbols("b:4"))
mid = cof((A + B) / 2)
need(A.det() - B.det() - sum(v * t for v, t in zip(mid, A - B)))
p = Matrix([x**3 + x * y**2 + 2 * x * y, y**3 - x**2 + x * y])
q = Matrix([x**2 + 3 * y * y - y, x**2 * y + x * y**3])


def div(v):
    return v[0].diff(x) + v[1].diff(y)


U = p.jacobian([x, y])
V = q.jacobian([x, y])
mid = cof((U + V) / 2)
for i in range(2):
    need(div(mid.row(i)))
need(div(mid.T * (p - q)) - U.det() + V.det())
assert expand(div(mid * (p - q)) - U.det() + V.det()) != 0
print("determinant polarization, row divergences, transpose control: PASS")
# Verify the translated divergence lift for monomials.
s, t = symbols("s t")
v = Matrix([z, w])
for i in range(5):
    for j in range(5 - i):
        g = (x - s * z) ** i * (y - s * w) ** j
        need(div(v * g) + g.diff(s))
        need(
            div(v * g.integrate((s, 0, 1))) - x**i * y**j + (x - z) ** i * (y - w) ** j
        )
print("15 translated divergence identities: PASS")
# Check the density sign and the Moser product derivative.
g = x**2 + y**2
F = Matrix([x**3 / 3, y**3 / 3])
rho = 1 + t * g
X = -F / rho
assert simplify(rho.diff(t) + div(rho * X)) == 0
assert simplify(rho.diff(t) + div(-rho * X)) != 0
print("volume flow and wrong-sign control: PASS")
# At the boundary an interpolated normal column may vary, but only
# its normal coordinate enters the determinant to leading order.
a, b, h, k = symbols("a b h k")
D = Matrix([[1 + h * (a - 1) + k * (a - 1), 0], [(h + k) * b, 1]])
need(D.det() - (1 + h * (a - 1) + k * (a - 1)))
print("collar leading determinant: PASS")

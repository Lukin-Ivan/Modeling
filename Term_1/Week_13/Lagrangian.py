import sympy as sp

t = sp.symbols('t', real=True, positive=True)
m1, m2, L1, L2, g = sp.symbols('m1 m2 L1 L2 g', real=True, positive=True)
phi1 = sp.Function('phi1')(t)
phi2 = sp.Function('phi2')(t)
q = sp.Matrix([phi1, phi2])
dq = q.diff(t)
ddq = q.diff(t, 2)
r1 = sp.Matrix([L1 * sp.sin(phi1), -L1 * sp.cos(phi1)])
r2 = r1 + sp.Matrix([L2 * sp.sin(phi2), -L2 * sp.cos(phi2)])
v1 = r1.diff(t)
v2 = r2.diff(t)
T = m1 * v1.dot(v1) / 2 + m2 * v2.dot(v2) / 2
V = m1 * g * r1[1] + m2 * g * r2[1]
L = sp.sympify(T - V)
sp.pprint(L)
R = PolynomialRing(QQ, 'r1,r2,r3')
r1, r2, r3 = R.gens()
#elementary sym functions:
e1 = r1 + r2 + r3
e2 = r1 * r2 + r2 * r3 + r3 * r1
e3 = r1 * r2 * r3

S = PolynomialRing(R, 'z')
z = S.gen()
T = PolynomialRing(S, 'x')
x = T.gen()
U = PolynomialRing(T, 'y')
y = U.gen()


#Computations for Section 4.4.1

#Computation of the branch divisor Delta_{p+q} in R_3 corresponding to choice of x such that x + y + p + q ~ K_C:
eq1 = z * (r1-x) * (r1-y) * (r1*z - r2) * (r1 * z - r3) - (r1*z - x) * (r1*z - y) * (r1- r2*z) * (r1 - r3*z)
eq2 = z * (r2-x) * (r2-y) * (r2*z - r1) * (r2 * z - r3) - (r2*z - x) * (r2*z - y) * (r2- r1*z) * (r2 - r3*z)
A1 = eq1.coefficients()[0]
A2 = eq2.coefficients()[0]
B1 = eq1.coefficients()[1]
B2 = eq2.coefficients()[1]
assert eq1 == A1 + B1*y
assert eq2 == A2 + B2*y
#eq1 and eq2 have a common solution when the coefficients of the linear relation are proportional
f = A1*B2 - B1*A2
#we factor out the following terms which are invertible on R_3:
h = f/((-r1 + r2) * z * (r2*z - r1) * (r1*z - r2) * (z - 1)^2)
#Equation 4.7:
assert h == ((z + 1) * e2) * x^2 - ((z * e1 * e2) + (z^2 + z + 1)*e3)*x + (z^2 + z) * e1 * e3
#((r1*r2 + r1*r3 + r2*r3)*z + r1*r2 + r1*r3 + r2*r3)*x^2 + (-r1*r2*r3*z^2 + (-r1^2*r2 - r1*r2^2 - r1^2*r3 - 4*r1*r2*r3 - r2^2*r3 - r1*r3^2 - r2*r3^2)*z - r1*r2*r3)*x + (r1^2*r2*r3 + r1*r2^2*r3 + r1*r2*r3^2)*z^2 + (r1^2*r2*r3 + r1*r2^2*r3 + r1*r2*r3^2)*z

#Check for Remark 4.7: The quanity below vanishes when a root of h (equation 4.7) collides with the preimage of a node.
assert h.subs(x = r1)*h.subs(x = r2)*h.subs(x = r3)*h.subs(x = z*r1)*h.subs(x = z*r2)*h.subs(x = z*r3) == r3^2 * r2^2 * (r2 + r3)^2 * r1^2 * (r1 + r3)^2 * (r1 + r2)^2 * z^3 * (-z*r1 + r3)^2 * (-z*r1 + r2)^2 * (-z*r2 + r3)^2 * (z*r3 - r1)^2 * (z*r3 - r2)^2 * (z*r2 - r1)^2


#Computations for Section 4.4.2

#Computation of the branch divisor Delta_{2p} in R_3 corresponding to choice of x such that x + y + 2p ~ K_C:
eq1 = (r1-x) * (r1-y) * (r1*z - r2) * (r1 * z - r3) - (r1*z - x) * (r1*z - y) * (r1- r2*z) * (r1 - r3*z)
eq2 = (r2-x) * (r2-y) * (r2*z - r1) * (r2 * z - r3) - (r2*z - x) * (r2*z - y) * (r2- r1*z) * (r2 - r3*z)
A1 = eq1.coefficients()[0]
A2 = eq2.coefficients()[0]
B1 = eq1.coefficients()[1]
B2 = eq2.coefficients()[1]
assert eq1 == A1 + B1*y
assert eq2 == A2 + B2*y
#eq1 and eq2 have a common solution when the coefficients of the linear relation are proportional
f = A1*B2 - B1*A2
#factor out common factors, which are invertible on R_3
h = f / ((-r1 + r2) * r3 * (z + 1) * (r2*z - r1) * (r1*z - r2) * (z - 1)^2)
#Equation 4.9
assert h == e1 * x^2 - e2* (1 + z) * x + e3 * (1 + z + z^2)

#Check for Remark 4.8 in the case D = 2p: The quantity below vanishes when a root of h (equation 4.9) collides with the preimage of a node.
assert h.subs(x = r1)*h.subs(x = r2)*h.subs(x = r3)*h.subs(x = z*r1)*h.subs(x = z*r2)*h.subs(x = z*r3) == r3^2 * r2^2 * r1^2 * (-z*r1 + r3)^2 * (-z*r1 + r2)^2 * (-z*r2 + r3)^2 * (z*r3 - r1)^2 * (z*r3 - r2)^2 * (z*r2 - r1)^2


#Computation of the branch divisor Delta_{2q} in R_3 corresponding to choice of x such that x + y + 2q ~ K_C:
eq1 = z^2 * (r1-x) * (r1-y) * (r1*z - r2) * (r1 * z - r3) - (r1*z - x) * (r1*z - y) * (r1- r2*z) * (r1 - r3*z)
eq2 = z^2 * (r2-x) * (r2-y) * (r2*z - r1) * (r2 * z - r3) - (r2*z - x) * (r2*z - y) * (r2- r1*z) * (r2 - r3*z)
A1 = eq1.coefficients()[0]
A2 = eq2.coefficients()[0]
B1 = eq1.coefficients()[1]
B2 = eq2.coefficients()[1]
assert eq1 == A1 + B1*y
assert eq2 == A2 + B2*y
#eq1 and eq2 have a common solution when the coefficients of the linear relation are proportional
f = A1*B2 - B1*A2
#factor out common factors, which are invertible on R_3
#Equation 4.10
h = f/((-r1 + r2) * r2 * r1 * z * (z + 1) * (r2*z - r1) * (r1*z - r2) * (z - 1)^2)
assert h == (1 + z + z^2) * x^2 - e1* (z^2 + z) * x + e2 * z^2

#Check for Remark 4.8 in the case D = 2q: The quantity below vanishes when a root of h (equation 4.10) collides with the preimage of a node.
assert h.subs(x = r1)*h.subs(x = r2)*h.subs(x = r3)*h.subs(x = z*r1)*h.subs(x = z*r2)*h.subs(x = z*r3) ==z^6 * (-z*r1 + r3)^2 * (-z*r1 + r2)^2 * (-z*r2 + r3)^2 * (z*r3 - r1)^2 * (z*r3 - r2)^2 * (z*r2 - r1)^2

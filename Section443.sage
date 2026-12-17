R = PolynomialRing(QQ, 'r1,r2,r3')
r1, r2, r3 = R.gens()
#elementary sym functions:
e1 = r1 + r2 + r3
e2 = r1 * r2 + r2 * r3 + r3 * r1
e3 = r1 * r2 * r3

S = PolynomialRing(R, 'z, zn')
z, zn = S.gens()
T = PolynomialRing(S,'x')
x = T.gen()
U = PolynomialRing(T, 'a')
a = U.gen()
V = PolynomialRing(U, 'b')
b = V.gen()

#Calculations for Section 4.4.3

#Computation of the branch divisor Delta_n in R_3 corresponding to choice of x such that x + D ~ K_C - n(p - q) - q
eq1 = z^2 * zn * (r1 - x) * (r1^2 - a * r1 + b) * (r1*z - r2) * (r1*z - r3) - (r1*z - x) * (r1^2*z^2 - r1*z * a + b) * (r1 - r2*z) * (r1 - r3*z)
eq2 = z^2 * zn * (r2 - x) * (r2^2 - a * r2 + b) * (r2*z - r1) * (r2*z - r3) - (r2*z - x) * (r2^2*z^2 - r2*z * a + b) * (r2 - r1*z) * (r2 - r3*z)
eq3 = z^2 * zn * (r3 - x) * (r3^2 - a * r3 + b) * (r3*z - r1) * (r3*z - r2) - (r3*z - x) * (r3^2*z^2 - r3*z * a + b) * (r3 - r1*z) * (r3 - r2*z)

#rewrite as linear system in b
A1 = eq1.coefficients()[0]
A2 = eq2.coefficients()[0]
A3 = eq3.coefficients()[0]
B1 = eq1.coefficients()[1]
B2 = eq2.coefficients()[1]
B3 = eq3.coefficients()[1]
assert eq1 == A1 + B1*b
assert eq2 == A2 + B2*b
assert eq3 == A3 + B3*b

#eq1, eq2, eq3 have a common solution for b when the 2 x 2 minors of the matrix [[A1,B1],[A2,B2],[A3,B3]] all vanish.
eq4 = A1*B2 - B1*A2
eq5 = A1*B3 - B1*A3
eq6 = A2*B3 - B2*A3

#each of these gives a linear condition on a
A4 = eq4.coefficients()[0]
A5 = eq5.coefficients()[0]
A6 = eq6.coefficients()[0]
B4 = eq4.coefficients()[1]
B5 = eq5.coefficients()[1]
B6 = eq6.coefficients()[1]
assert eq4 == A4 + B4*a
assert eq5 == A5 + B5*a
assert eq6 == A6 + B6*a


#eq4, eq5, eq6 have a common solution for a when the 2 x 2 minors of the matrix [[A4,B4],[A5,B5],[A6,B6]] all vanish.

eq7 = A4*B5 - B4*A5
eq8 = A4*B6 - B4*A6
eq9 = A5*B6 - B5*A6

#divide each of these equations by a unit on R_3 times a linear term ci*x + di where ci and di defined as follows:
c1 = (z^4*zn - 1)*r1^2 + (-z^3*zn + z)*r1*r2 + (-z^3*zn + z)*r1*r3 + (z^2*zn - z^2)*r2*r3
c2 = (-z^3*zn + z)*r1*r2 + (z^4*zn - 1)*r2^2 + (z^2*zn - z^2)*r1*r3 + (-z^3*zn + z)*r2*r3
c3 = (z^2*zn - z^2)*r1*r2 + (-z^3*zn + z)*r1*r3 + (-z^3*zn + z)*r2*r3 + (z^4*zn - 1)*r3^2
d1 = (-z^4*zn + z)*r1^3 + (z^3*zn - z^2)*r1^2*r2 + (z^3*zn - z^2)*r1^2*r3 + (z^3 - z^2*zn)*r1*r2*r3
d2 = (z^3*zn - z^2)*r1*r2^2 + (-z^4*zn + z)*r2^3 + (z^3 - z^2*zn)*r1*r2*r3 + (z^3*zn - z^2)*r2^2*r3
d3 = (z^3 - z^2*zn)*r1*r2*r3 + (z^3*zn - z^2)*r1*r3^2 + (z^3*zn - z^2)*r2*r3^2 + (-z^4*zn + z)*r3^3
#we also divide out units on R_3
h7 = eq7/((-r1 + r3) * (-r1 + r2) * (-r2 + r3) * (zn - 1) * (r3*z - r1) * (r3*z - r2) * (r2*z - r1) * (r2*z - r3) * (r1*z - r2) * (r1*z - r3) * (z*zn - 1) * z^3 * (c1*x + d1))
h8 = eq8/((-r1 + r3) * (-r1 + r2) * (-r2 + r3) * (zn - 1) * (r3*z - r1) * (r3*z - r2) * (r2*z - r1) * (r2*z - r3) * (r1*z - r2) * (r1*z - r3) * (z*zn - 1) * z^3 * (c2*x + d2))
h9 = eq9/((-r1 + r3) * (-r1 + r2) * (-r2 + r3) * (zn - 1) * (r3*z - r1) * (r3*z - r2) * (r2*z - r1) * (r2*z - r3) * (r1*z - r2) * (r1*z - r3) * (z*zn - 1) * z^3 * (c3*x + d3))
#Equation 4.10
assert h7 == h8 == h9 == (z^2*zn - 1) * x^3 - e1 * (z^2*zn - z) * x^2 + e2 * (z^2*zn - z^2) * x - e3 * (z^2*zn - z^3)

#We claim that the three linear terms ci*x + di have no common vanishing on R_3. It suffices to show that V(c1*d2 - c2*d1, c1*d3 - d1*c3, c2*d3 - d2*c3) is empty.
#Each of these is a product of a unit on R_3 times a homogeneous quadratic form in r1,r2,r3
q = matrix([[0, (z^2*zn - 1) * (z^3*zn - 1)/2, (-1) * (zn - 1) * z * (z^3*zn - 1)/2],[(z^2*zn - 1) * (z^3*zn - 1)/2, 0, (-1) * (zn - 1) * z * (z^3*zn - 1)/2],[(-1) * (zn - 1) * z * (z^3*zn - 1)/2,(-1) * (zn - 1) * z * (z^3*zn - 1)/2, (zn - 1) * z^2 * (z*zn - 1)]])
q12 = S((matrix([r1,r2,r3])*q*matrix([[r1],[r2],[r3]]))[0][0])
q13 = S((matrix([r1,r3,r2])*q*matrix([[r1],[r3],[r2]]))[0][0])
q23 = S((matrix([r2,r3,r1])*q*matrix([[r2],[r3],[r1]]))[0][0])
assert c1*d2 - d1*c2 == ((-r1 + r2) * z * (-z*r1 + r2) * (z*r2 - r1)) * q12
assert c1*d3 - d1*c3 == ((-r1 + r3) * z * (-z*r1 + r3) * (z*r3 - r1)) * q13
assert c2*d3 - d2*c3 == ((-r2 + r3) * z * (-z*r2 + r3) * (z*r3 - r2)) * q23

#If n = -3, then z^3*zn - 1 = 0, so the following shows that q(X,Y,Z) is a unit multiple of Z^2
assert q == matrix([[0, 0, 0], [0,0,0],[0,0,(zn - 1) * z^2 * (z*zn - 1)]]) + (z^3*zn - 1) * matrix([[0, 1/2*z^2*zn - 1/2, (-1/2)*z*zn + 1/2*z],[1/2*z^2*zn - 1/2, 0, (-1/2)*z*zn + 1/2*z],[(-1/2)*z*zn + 1/2*z, (-1/2)*z*zn + 1/2*z, 0]])

#Now suppose n != -3.
#Then, q.det() is a unit (recall n != 0, 1,-1,-2):
assert q.det() == (-1/4) * (zn - 1) * zn * (z + 1) * (z - 1)^2 * z^2 * (z^2*zn - 1) * (z^3*zn - 1)^2
#It follows that q is irreducible. Hence, V(q12, q13, q23) consists of at most 4 points. Since V(q12, q13, q23) is symmetric with respect to permuting r_1, r_2, r_3,
#any common solution (r_1, r_2, r_3) must have non-trivial stabilizer of the S_3 action permuting the points.

#Case 1: A transposition stabilizes (r_1, r_2, r_3)
#If two coordinates are equal, WLOG, assume r1 = r2.
#Compute restriction of the homogeneous quadratic equations to the line r1 = r2 in P^2
A.<r1,r2,r3,z,zn> = PolynomialRing(QQ,'r1,r2,r3,z,zn')
res_q12 = A(q12).subs(r1 = r2)
res_q13 = A(q13).subs(r1 = r2)
res_q23 = A(q23).subs(r1 = r2)
assert res_q13 == res_q23 and res_q12 != res_q13

#coefficients of q13 and q12 restricted to r1 = r2:
dd1 = [z^5*zn^2 - z^3*zn - z^2*zn + 1, -2*z^4*zn^2 + 2*z^4*zn + 2*z*zn - 2*z, z^3*zn^2 - z^3*zn - z^2*zn + z^2, 0]
dd2 = [0, z^5*zn^2 - z^3*zn - z^2*zn + 1, -2*z^4*zn^2 + 2*z^4*zn + 2*z*zn - 2*z, z^3*zn^2 - z^3*zn - z^2*zn + z^2]
dd3 = [(-z^4*zn^2 + z^4*zn + z^3*zn^2 - z^3*zn - z^2*zn + z^2 + z*zn - z), (z^5*zn^2 - z^4*zn^2 + z^4*zn - z^3*zn - z^2*zn + z*zn - z + 1), 0, 0]
dd4 = [0, (-z^4*zn^2 + z^4*zn + z^3*zn^2 - z^3*zn - z^2*zn + z^2 + z*zn - z), (z^5*zn^2 - z^4*zn^2 + z^4*zn - z^3*zn - z^2*zn + z*zn - z + 1), 0]
assert dd1[0]*r2^2 + dd1[1]*r2*r3 + dd1[2]*r3^2 == res_q12
assert dd3[0]*r2^2 + dd3[1]*r2*r3 + dd3[2]*r3^2 == res_q13

#compute the resultant of these homogeneous degree 2 polynomials in r2 and r3
dd = matrix([dd1,dd2,dd3,dd4])
#Equation 4.11 
assert dd.det() == (zn - 1) * (z + 1) * z^2 * (z - 1)^4 * (z*zn - 1)^2 * (z^2*zn - 1) * (z^2*zn + z + 1) * (z^2*zn + z*zn + 1) * (z^3*zn^2 + 2*z^2*zn + 2*z*zn + 1)

#If no two coordinates are equal, then WLOG, assume [r_1:r_2:r_3] = [1: -1: 0]. This point is not a root of q.
assert S((matrix([1,-1,0])*q*matrix([[1],[-1],[0]]))[0][0]) == - (z^2*zn - 1)*(zn*z^3 - 1)

#Case 2: The stabilizer contains a 3-cycle. It remains to treat the case [r_1:r_2:r_3] = [1: w: w^2] for w a primitive cube root of unity.
K.<w> = CyclotomicField(3)
Z.<z,zn> = PolynomialRing(K,'z,zn')
#copy definition of q
q = matrix([[0, (z^2*zn - 1) * (z^3*zn - 1)/2, (-1) * (zn - 1) * z * (z^3*zn - 1)/2],[(z^2*zn - 1) * (z^3*zn - 1)/2, 0, (-1) * (zn - 1) * z * (z^3*zn - 1)/2],[(-1) * (zn - 1) * z * (z^3*zn - 1)/2,(-1) * (zn - 1) * z * (z^3*zn - 1)/2, (zn - 1) * z^2 * (z*zn - 1)]])
v = matrix([[1],[w],[w^2]])
vT = matrix([1,w,w^2])
qs = vT*q*v
#Equation 4.12, showing that [1: w: w^2] is not a root of q since the below is non-vanishing
assert qs[0][0] == (w) * (z + (-w)) * (z + (w + 1)) * (z*zn - 1) * (z^2*zn - 1)


#Equation 4.10 was (z^2*zn - 1) * x^3 - e1 * (z^2*zn - z) * x^2 + e2 * (z^2*zn - z^2) * x - e3 * (z^2*zn - z^3). We set (e_1,e_2,e_3) = (0, 1, 0)
R = PolynomialRing(QQ, 'r1,r2,r3')
r1, r2, r3 = R.gens()
S = PolynomialRing(R, 'z, zn')
z, zn = S.gens()
specialized = (z^2*zn - 1) * x^3 + (z^2*zn - z^2) * x
#Equation 4.13, showing that the discriminant of this specialization is non-vanishing
assert specialized.discriminant() == (-4) * (zn - 1)^3 * z^6 * (z^2*zn - 1)

#Check for Remark 4.8
h = h7
assert h.subs(x = r1)*h.subs(x = r2)*h.subs(x = r3)*h.subs(x = z*r1)*h.subs(x = z*r2)*h.subs(x = z*r3) == r3^2 * r2^2 * r1^2 * zn^3 * (z - 1)^6 * z^6 * (r3*z - r1)^2 * (r3*z - r2)^2 * (r2*z - r1)^2 * (r2*z - r3)^2 * (r1*z - r2)^2 * (r1*z - r3)^2
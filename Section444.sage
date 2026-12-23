R = PolynomialRing(QQ, 'r1,r2,r3')
r1, r2, r3 = R.gens()
#elementary sym functions:
e1 = r1 + r2 + r3
e2 = r1 * r2 + r2 * r3 + r3 * r1
e3 = r1 * r2 * r3

S = PolynomialRing(R, 'z,zn')
z,zn = S.gens()
T = PolynomialRing(S, 'x')
x = T.gen()
U = PolynomialRing(T, 'y')
y = U.gen()

#Calculations for Lemma 4.10
#Case 1: x in C minus q
#Equations defining x,y such that n(p - q) ~ x - y
eq1 = (r1 - y)*(z*r1 - x) - (r1 - x)*zn*(z*r1 - y)
eq2 = (r2 - y)*(z*r2 - x) - (r2 - x)*zn*(z*r2 - y)
eq3 = (r3 - y)*(z*r3 - x) - (r3 - x)*zn*(z*r3 - y)

#Rewrite as linear system in y
A1 = eq1.coefficients()[0]
A2 = eq2.coefficients()[0]
A3 = eq3.coefficients()[0]
B1 = eq1.coefficients()[1]
B2 = eq2.coefficients()[1]
B3 = eq3.coefficients()[1]
assert eq1 == A1 + B1*y
assert eq2 == A2 + B2*y
assert eq3 == A3 + B3*y

#These linear equations in y have a common solution when the 2 x 2 minors vanish
m1 = A1*B2 - B1*A2
m2 = A1*B3 - B1*A3
m3 = A2*B3 - B2*A3

#If y = q, then the relevant equations are the the simultaneous vanishing of B1, B2, B3.  If these all vanish, then m1, m2, m3 al vanish,
#so it suffices to check where these have a common zero. 

#The minors m1 and m2 have a common zero when their resultant vanishes, but the resultant is non-vanishing on R_3
assert m1.resultant(m2) == (-1) * (-z + zn) * zn * (-r1 + r3)^2 * (-r1 + r2)^2 * (-r2 + r3)^2 * (z - 1)^2 * z^2 * r1^2 * (zn - 1)^4 * (z*zn - 1)

#Case 2: x = q
#Equations for y such that n(p - q) ~ q - y, i.e., np + y ~ (n+1)q
eq1 = (r1 - y) - zn*(z*r1 - y)
eq2 = (r2 - y) - zn*(z*r2 - y)
eq3 = (r3 - y) - zn*(z*r3 - y)

#Rewrite as linear system in y
A1 = eq1.coefficients()[0]
A2 = eq2.coefficients()[0]
A3 = eq3.coefficients()[0]
B1 = eq1.coefficients()[1]
B2 = eq2.coefficients()[1]
B3 = eq3.coefficients()[1]
assert eq1 == A1 + B1*y
assert eq2 == A2 + B2*y
assert eq3 == A3 + B3*y

#These linear equations in y have a common solution when the 2 x 2 minors vanish
m1 = A1*B2 - B1*A2
m2 = A1*B3 - B1*A3
m3 = A2*B3 - B2*A3

#these minors factor as follows; since n \neq \pm 1 mod k, they are all units on R_3
assert m1 == (-r1 + r2) * (zn - 1) * (z*zn - 1)
assert m2 == (-r1 + r3) * (zn - 1) * (z*zn - 1)
assert m3 == (-r2 + r3) * (zn - 1) * (z*zn - 1)

#Setting up the conditions D_1, D_2, D_3 must satisfy for Equation 4.15
ZR = PolynomialRing(R,'z,zm,zn') #zeta, zeta^m, zeta^n, polynomial ring over R
z, zm, zn = ZR.gens()
A = PolynomialRing(ZR,'a')
a = A.gen()
B = PolynomialRing(A,'b')
b = B.gen()
AA = PolynomialRing(B,'x')
x = AA.gen()

P1 = x^2 - a*x + b #the polynomial defining the divisor D_1. Here a = a_1 and b = b_1

#Coefficients of the linear system defined in 4.18
A1 = P1(r1)*zn*z*r1 - P1(z*r1)*r1
B1 = P1(z*r1) - zn*P1(r1)
C1 = r1^2*P1(z*r1) - zn*z^2*r1^2*P1(r1)

A2 = P1(r2)*zn*z*r2 - P1(z*r2)*r2
B2 = P1(z*r2) - zn*P1(r2)
C2 = r2^2*P1(z*r2) - zn*z^2*r2^2*P1(r2)

A3 = P1(r3)*zn*z*r3 - P1(z*r3)*r3
B3 = P1(z*r3) - zn*P1(r3)
C3 = r3^2*P1(z*r3) - zn*z^2*r3^2*P1(r3)

N = matrix([[A1,B1,C1],[A2,B2,C2],[A3,B3,C3]]) #this matrix has a kernel when there exists another degree 2 divisor D_2 such that D_1 - D_2 = n(p - q)

#Define similar quantities with zn replaced by zm
AA1 = P1(r1)*zm*z*r1 - P1(z*r1)*r1
BB1 = P1(z*r1) - zm*P1(r1)
CC1 = r1^2*P1(z*r1) - zm*z^2*r1^2*P1(r1) 

AA2 = P1(r2)*zm*z*r2 - P1(z*r2)*r2
BB2 = P1(z*r2) - zm*P1(r2)
CC2 = r2^2*P1(z*r2) - zm*z^2*r2^2*P1(r2)

AA3 = P1(r3)*zm*z*r3 - P1(z*r3)*r3
BB3 = P1(z*r3) - zm*P1(r3)
CC3 = r3^2*P1(z*r3) - zm*z^2*r3^2*P1(r3)

M = matrix([[AA1,BB1,CC1],[AA2,BB2,CC2],[AA3,BB3,CC3]]) #this matrix has a kernel when there exists another degree 2 divisor D_3 such that D_1 - D_3 = m(p - q)

#Calculations for Lemma 4.11, checking the conditions for when D_1 meets the preimage of a node. WLOG, it suffices to treat the case r_i = r_1.
NNdet = N.det()
n = NNdet.subs(b = a*r1 - r1^2)
#Divide out units and the known root a = r1*z + r1 
nn = A(n/((-1) * (-r1 + r3) * (-r1 + r2) * (-r2 + r3) * r1 * (zn - 1) * (z - 1) * (r3*z - r1) * (r2*z - r1) * (a + (-r1)*z - r1)))

MMdet = M.det()
m = MMdet.subs(b = a*r1 - r1^2)
#Divide out units and the known root a = r1*z + r1 
mm = A(m/((-1) * (-r1 + r3) * (-r1 + r2) * (-r2 + r3) * r1 * (zm - 1) * (z - 1) * (r3*z - r1) * (r2*z - r1) * (a + (-r1)*z - r1)))

#The resultant of nn and mm is a unit on R_3
assert nn.resultant(mm) == r3 * r2 * (-zn + zm)^2 * (z - 1)^2 * z^2 * (r3*z - r2) * (r2*z - r3)

#We also check when the support of D_1 meets \zeta*r_i. WLOG, it suffices to treat the case r_i = r_1.
n_z = NNdet.subs(b = a*z*r1 - (z*r1)^2)
nn_z = A(n_z/((-1) * (-r1 + r3) * (-r1 + r2) * (-r2 + r3) * r1 * zn * (zn - 1) * (z - 1) * (r1*z - r2) * (r1*z - r3) * z^2 * (a + (-r1)*z - r1)))

m_z = MMdet.subs(b = a*z*r1 - (z*r1)^2)
mm_z = A(m_z/((-1) * (-r1 + r3) * (-r1 + r2) * (-r2 + r3) * r1 * zm * (zm - 1) * (z - 1) * (r1*z - r2) * (r1*z - r3) * z^2 * (a + (-r1)*z - r1)))

#The resultant of nn_z and mm_z is a unit on R_3
assert nn_z.resultant(mm_z) == r3 * r2 * (-zn + zm)^2 * (z - 1)^2 * z^2 * (r3*z - r2) * (r2*z - r3)


#Expanding det N and det M as polynomials in b with coefficients polynomials in a:
Ndet = N.det().coefficients()
N0 = Ndet[0] #coefficient of b^0
N1 = Ndet[1] #coefficient of b^1
N2 = Ndet[2] #coefficient of b^2
N3 = Ndet[3] #coefficient of b^3

Mdet = M.det().coefficients()
M0 = Mdet[0] #coefficient of b^0
M1 = Mdet[1] #coefficient of b^1
M2 = Mdet[2] #coefficient of b^2
M3 = Mdet[3] #coefficient of b^3

#Equation 4.19
assert M3 == (-1) * (-r1 + r3) * (-r1 + r2) * (-r2 + r3) * (zm - 1) * (z*zm - 1) * (z^2*zm - 1)
assert N3 == (-1) * (-r1 + r3) * (-r1 + r2) * (-r2 + r3) * (zn - 1) * (z*zn - 1) * (z^2*zn - 1)

#pre-multiply the generic expression for the resultant of two degree 3 polynomials with coefficients n_i and m_i
mn.<n0,n1,n2,n3,m0,m1,m2,m3> = PolynomialRing(QQ,'n0,n1,n2,n3,m0,m1,m2,m3')
res = matrix([[n0, n1, n2, n3, 0, 0],[0, n0, n1, n2, n3, 0], [0, 0, n0, n1, n2, n3], [m0, m1, m2, m3, 0, 0],[0, m0, m1, m2, m3, 0], [0, 0, m0, m1, m2, m3]]).det()

RES = res.subs(n0 = N0, n1 = N1, n2 = N2, n3 = N3, m0 = M0, m1 = M1, m2 = M2, m3 = M3)

#It turns out res factors. We divide out the following terms which are units and the three linear factors a - (ri + z*ri)
deg6 = A(RES/(r3 * r2 * r1 * (r3*z - r1) * (r3*z - r2) * (r2*z - r1) * (r2*z - r3) * (r1*z - r2) * (r1*z - r3) * (zn - 1)^3 * (-zm + zn)^3 * (zm - 1)^3 * (z - 1)^3 * (-r1 + r3)^6 * (-r1 + r2)^6 * (-r2 + r3)^6 * z^6 * (a + (-r1)*z - r1) * (a + (-r2)*z - r2) * (a + (-r3)*z - r3)))

s1 = deg6.subs(a = r1 + z*r1)
s2 = deg6.subs(a = r2 + z*r2)
s3 = deg6.subs(a = r3 + z*r3)
ss = s1*s2*s3

Z.<z,zm,zn> = PolynomialRing(QQ,'z,zm,zn') #zeta, zeta^m, zeta^n
EZ.<e1,e2,e3> = PolynomialRing(Z,'e1,e2,e3') #elementary symmetric polynomials over Z

ee = [r1 + r2 + r3, r1*r2 + r1*r3 + r2*r3, r1*r2*r3]
#Input: a symmetric polynomial in r1,r2,r3
#Output: its form as a polynomial in the elementary symmetric polynomials e1,e2,e3
def sym_to_elem(f):
    f = R(f)
    g = EZ(0)
    while f != 0:
        a, b, c = f.lm().degrees()
        if not (a >= b >= c):
            raise ValueError("f is not symmetric")
        coeff = f.lc()
        g = g + coeff * e1^(a-b) * e2^(b-c) * e3^c
        f = f - coeff * ee[0]^(a-b) * ee[1]^(b-c) * ee[2]^c
    return g

ss_elem_coeffs = [EZ(sym_to_elem(l)) for l in ss.coefficients()] #list of coefficients as elem sym functions, coerced into EZ
ss_mons = [Z(m) for m in ss.monomials()] #turn the monomials into elements of Z so they can multiply with the e_i's in EZ
ss_new = sum([ss_elem_coeffs[i]*ss_mons[i] for i in [0..len(ss_mons)-1]]) #zip back together

H1 = z^2*zm*zn + z*zm*zn + z^2 - 3*z*zm - 3*z*zn + zm*zn + z + 1
H2 = z^4*zm*zn + 2*z^3*zm*zn - 3*z^2*zm - 3*z^2*zn + 2*z + 1
#equation 4.23:
assert ss_new.subs(e1 = 0, e2 = 0, e3 = 1) == (-1) * (z^2 + z + 1)^3 * H1^3 * H2^6


#The coefficients c_i in Equation 4.21
L = deg6.coefficients() #list of coefficients of a^i as polynomials in z,zm,zn whose coefficients are polynomials in r1,r2,r3


#The coefficients c_i in Equation 4.21 now as polynomials in e1,e2,e3 whose coefficients are polynomials in z,zm,zn
LL = []

for i in [0..6]:
	elem_coeffs = [EZ(sym_to_elem(l)) for l in L[i].coefficients()] #list of coefficients as elem sym functions, coerced into EZ
	mons = [Z(m) for m in L[i].monomials()] #turn the monomials into elements of Z so they can multiply with the e_i's in EZ
	new_coeff = sum([elem_coeffs[i]*mons[i] for i in [0..len(mons)-1]]) #zip back together
	LL.append(new_coeff)

#then, set (e1,e2,e3) = (0, 1, 0) in the coefficients of Equation 4.21
C0 = Z(LL[0].subs(e1=0,e2=1,e3=0))
C1 = Z(LL[1].subs(e1=0,e2=1,e3=0))
C2 = Z(LL[2].subs(e1=0,e2=1,e3=0))
C3 = Z(LL[3].subs(e1=0,e2=1,e3=0))
C4 = Z(LL[4].subs(e1=0,e2=1,e3=0))
C5 = Z(LL[5].subs(e1=0,e2=1,e3=0))
C6 = Z(LL[6].subs(e1=0,e2=1,e3=0))

#the generic expression for the discriminant of a degree 6 polynomial with coefficients c_i
C.<c0,c1,c2,c3,c4,c5,c6> = PolynomialRing(QQ,'c0,c1,c2,c3,c4,c5,c6')
CC.<x> = PolynomialRing(C,'x')
f = c0 + c1*x + c2*x^2 + c3*x^3 + c4*x^4 + c5*x^5 + c6*x^6
disc = f.discriminant()

#substitute into the discriminant the coefficients of Equation 4.21, appropriately specialized
DISC = disc.subs(c0 = C0, c1 = C1, c2 = C2, c3 = C3, c4 = C4, c5 = C5, c6 = C6)

hmn = (-z^4*zm*zn + z^3*zm*zn^2 + z^3*zn^2 - z^2*zm*zn - 2*z^2*zn^2 + 2*z^2*zm + z^2*zn - z*zm - z + zn)
hnm = (-z^4*zm*zn + z^3*zm^2*zn + z^3*zm^2 - 2*z^2*zm^2 - z^2*zm*zn + z^2*zm + 2*z^2*zn - z*zn - z + zm)
#Equation 4.24
assert DISC == (-64) * (-z + zn) * (-z + zm) * (-zm + zn)^4 * (zn - 1)^4 * (zm - 1)^4 * (z + 1)^4 * (z - 1)^6 * z^15 * (-z*zm + zn) * (z*zn - zm) * (z*zn - 1)^7 * (z*zm - 1)^7 * hmn^4 * hnm^4


#In cases (1), (2), (3), directly compute delta_{m,n} at (e1 = w^4 + 2*w^3 + 3*w^2 + 2*w + 1, e2 = w^2, e3 = w^4) 

for (k, n, m) in [(10, 2, 7), (18, 2, 14), (30, 3, 27)]:
    K.<w> = CyclotomicField(2*k) #w = \xi is a 2kth root of unity
    Ci = [] #the coefficients ci of Equation 4.21 specialized at (e1, e2, e3) = (w^4 + 2*w^3 + 3*w^2 + 2*w + 1, w^2, w^4)
    for i in [0..6]:
        mlist = [EZ(mon).subs(e1 = w^4 + 2*w^3 + 3*w^2 + 2*w + 1, e2 = w^2, e3 = w^4) for mon in LL[i].monomials()]
        clist = [co.subs(z = w^2, zm = w^(2*m), zn = w^(2*n)) for co in LL[i].coefficients()]
        Ci.append(sum([mlist[i]*clist[i] for i in [0..len(mlist)-1]]))
    delta = disc.subs(c0 = Ci[0], c1 = Ci[1], c2 = Ci[2], c3 = Ci[3], c4 = Ci[4], c5 = Ci[5], c6 = Ci[6])
    #equation 4.26:
    assert delta != 0


###Finally special case (4) is the infinite family m = 2n and n + 1 = k/2. We redo calculations from the start working over
ZR = LaurentPolynomialRing(R,'z')
z = ZR.gen()
zn = -z^(-1)
zm = zn^2
A = PolynomialRing(ZR,'a')
a = A.gen()
B = PolynomialRing(A,'b')
b = B.gen()
AA = PolynomialRing(B,'x')
x = AA.gen()

P1 = x^2 - a*x + b #polynomial defining the divisor D_1 which is a node of the (4,4) curve

A1 = P1(r1)*zn*z*r1 - P1(z*r1)*r1
B1 = P1(z*r1) - zn*P1(r1)
C1 = zn*z^2*r1^2*P1(r1) - r1^2*P1(z*r1)

A2 = P1(r2)*zn*z*r2 - P1(z*r2)*r2
B2 = P1(z*r2) - zn*P1(r2)
C2 = zn*z^2*r2^2*P1(r2) - r2^2*P1(z*r2)

A3 = P1(r3)*zn*z*r3 - P1(z*r3)*r3
B3 = P1(z*r3) - zn*P1(r3)
C3 = zn*z^2*r3^2*P1(r3) - r3^2*P1(z*r3)

N = matrix([[A1,B1,C1],[A2,B2,C2],[A3,B3,C3]]) #this matrix has a kernel when there exists another degree 2 divisor D_2 such that D_1 - D_2 = n(p - q)

Ndet = N.det().coefficients()

N0 = Ndet[0] #coefficient of b^0
N1 = Ndet[1] #coefficient of b^1
N2 = Ndet[2] #coefficient of b^2
N3 = Ndet[3] #coefficient of b^3

AA1 = P1(r1)*zm*z*r1 - P1(z*r1)*r1
BB1 = P1(z*r1) - zm*P1(r1)
CC1 = zm*z^2*r1^2*P1(r1) - r1^2*P1(z*r1)

AA2 = P1(r2)*zm*z*r2 - P1(z*r2)*r2
BB2 = P1(z*r2) - zm*P1(r2)
CC2 = zm*z^2*r2^2*P1(r2) - r2^2*P1(z*r2)

AA3 = P1(r3)*zm*z*r3 - P1(z*r3)*r3
BB3 = P1(z*r3) - zm*P1(r3)
CC3 = zm*z^2*r3^2*P1(r3) - r3^2*P1(z*r3)

M = matrix([[AA1,BB1,CC1],[AA2,BB2,CC2],[AA3,BB3,CC3]]) #this matrix has a kernel when there exists another degree 2 divisor D_3 such that D_1 - D_3 = m(p - q)

Mdet = M.det().coefficients()


M0 = Mdet[0] #coefficient of b^0
M1 = Mdet[1] #coefficient of b^1
M2 = Mdet[2] #coefficient of b^2
#note that the coefficient of b^3 vanishes.
assert M.det().degree() == 2

#pre-multiply the generic expression for the resultant of a degree 3 polynomial and degree 2 polynomial with coefficients n_i and m_i respectively
res = matrix([[n0, n1, n2, n3, 0],[0, n0, n1, n2, n3], [m0, m1, m2, 0, 0],[0, m0, m1, m2, 0], [0, 0, m0, m1, m2]]).det()
#substitute in the coefficients of det N and det M into the resultant formula
RES = res.subs(n0 = N0, n1 = N1, n2 = N2, n3 = N3, m0 = M0, m1 = M1, m2 = M2)


#now it is convenient to clear denominators
P = PolynomialRing(R,'z')
z = P.gen()
AP = PolynomialRing(P,'a')
a = AP.gen()

#It turns out res factors. We divide out the following terms, and also clear denominators by multiplying through by z^11
deg6 = AP(z^11*RES/(r3 * r2 * r1 * (r3*z - r1) * (r3*z - r2) * (r2*z - r1) * (r2*z - r3) * (r1*z - r2) * (r1*z - r3) * (-r1 + r3)^5 * (-r1 + r2)^5 * (-r2 + r3)^5 * (z + 1)^7 * (z - 1)^9 * (a - r1*z - r1) * (a - r2*z - r2) * (a - r3*z - r3)))

#coefficients c_i as in Equation 4.27
L = deg6.coefficients() #list of coefficients of a^i as polynomials in z whose coefficients are polynomials in r1,r2,r3

Z = PolynomialRing(QQ,'z') #z = zeta
z = Z.gen()
W = PolynomialRing(QQ,'w') #w = xi with w^2 = z
w = W.gen()
EW = PolynomialRing(W,'e1,e2,e3') #elementary symmetric polynomials. Putting e_i's over zeta makes substituting different e_i easier, but we could also rearrange and make it a polynomial in z,zm,zn whose coefficients are polynomials in the ei.
e1, e2, e3 = EW.gens()

#Input: a symmetric polynomial in r1,r2,r3
#Output: its form as a polynomial in the elementary symmetric polynomials e1,e2,e3
def sym_to_elem(f):
    f = R(f)
    g = EW(0)
    while f != 0:
        a, b, c = f.lm().degrees()
        if not (a >= b >= c):
            raise ValueError("f is not symmetric")
        coeff = f.lc()
        g = g + coeff * e1^(a-b) * e2^(b-c) * e3^c
        f = f - coeff * ee[0]^(a-b) * ee[1]^(b-c) * ee[2]^c
    return g

LL = [] #list of coefficients of a^i as polynomials in e1,e2,e3 whose coefficients are polynomials in w where w^2 = z

for i in [0..6]:
    elem_coeffs = [EW(sym_to_elem(l)) for l in L[i].coefficients()] #list of coefficients as elem sym functions, coerced into EW
    mons = [Z(m).subs(z = w^2) for m in L[i].monomials()] #turn the monomials into elements of Z so one can substitute in z = w^2
    new_coeff = sum([elem_coeffs[i]*mons[i] for i in [0..len(mons)-1]]) #zip back together
    LL.append(new_coeff)

#substitute the special point in the LHS of equation 4.28 into the coefficients in equation 4.27
C0 = LL[0].subs(e1 = w^4 + 2*w^3 + 3*w^2 + 2*w + 1, e2 = w^2, e3 = w^4)
C1 = LL[1].subs(e1 = w^4 + 2*w^3 + 3*w^2 + 2*w + 1, e2 = w^2, e3 = w^4)
C2 = LL[2].subs(e1 = w^4 + 2*w^3 + 3*w^2 + 2*w + 1, e2 = w^2, e3 = w^4)
C3 = LL[3].subs(e1 = w^4 + 2*w^3 + 3*w^2 + 2*w + 1, e2 = w^2, e3 = w^4)
C4 = LL[4].subs(e1 = w^4 + 2*w^3 + 3*w^2 + 2*w + 1, e2 = w^2, e3 = w^4)
C5 = LL[5].subs(e1 = w^4 + 2*w^3 + 3*w^2 + 2*w + 1, e2 = w^2, e3 = w^4)
C6 = LL[6].subs(e1 = w^4 + 2*w^3 + 3*w^2 + 2*w + 1, e2 = w^2, e3 = w^4)

DISC = disc.subs(c0 = C0, c1 = C1, c2 = C2, c3 = C3, c4 = C4, c5 = C5, c6 = C6)

#the polynomials p_d(\xi) of degree d
p11 = w^11 + 6*w^10 + 21*w^9 + 50*w^8 + 89*w^7 + 124*w^6 + 140*w^5 + 120*w^4 + 82*w^3 + 44*w^2 + 20*w + 4
p12 = 4*w^12 + 28*w^11 + 108*w^10 + 280*w^9 + 535*w^8 + 779*w^7 + 861*w^6 + 710*w^5 + 436*w^4 + 206*w^3 + 81*w^2 + 23*w + 3
p28 = 8*w^28 + 48*w^27 + 216*w^26 + 688*w^25 + 1855*w^24 + 4172*w^23 + 8254*w^22 + 14512*w^21 + 23417*w^20 + 33440*w^19 + 44502*w^18 + 55500*w^17 + 65613*w^16 + 69768*w^15 + 70596*w^14 + 68208*w^13 + 63502*w^12 + 51936*w^11 + 40460*w^10 + 29880*w^9 + 21429*w^8 + 12172*w^7 + 6462*w^6 + 3200*w^5 + 1705*w^4 + 496*w^3 + 134*w^2 + 44*w + 7

#Equation 4.28
assert DISC == -64 * w^24 * (w^2 - w + 1) * (w^2 + 1) * (w^4 + 1)^2 * p11^4 * p12 * p28^2

#It suffices to check that p11, p12, p28 are nonzero when k \leq 28 directly in the 2kth cyclotomic field
for k in [6..28]:
    K.<xi> = CyclotomicField(2*k)
    assert DISC.subs(w = xi) != 0


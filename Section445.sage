#Helper functions for Section 4.4.5

#Input: a list L (possibly with repetitions) and an integer partition p of len(L)
#Output: a list of all partitions of L into sizes dictated by the integer partition
def ListPartitions(L, p):
    #add an extra value so that L now has no repeats
    L = [(L[i], i) for i in range(len(L))]
    S = SetPartitions(L, p).list()
    #strip the extra value and sort
    T = [[[i[0] for i in j] for j in k] for k in S]
    for k in T:
        for j in k:
            j.sort()
        k.sort()
    #convert entries to tuples so that can turn into a set
    T = [tuple([tuple(j) for j in k]) for k in T]
    return list(set(T))


#\zeta^0 and \zeta^{m+n} occur with the same sign in H1, so if they are grouped together then m+n = k/2. 
#\zeta^{n+1} and \zeta^{m+1} occur with the same sign in H1, so if they are grouped together then m-n = k/2
#If both of these hold, then 2m = k, so either m = k (contradiction) or m = k/2, which implies n = 0 (contradiction)
#Input: Partiton of expn
#Output: True if (0, m+n) and (n+1, m+1) are grouped together
def Group_Test_H1(r):
    if (0, m+n) in r or (m+n, 0) in r:
        if (n+1, m+1) in r or (m+1, n+1) in r:
            return True
    return False


#\zeta and \zeta^{n+2} (resp. \zeta^{m+2}) appear with opposite sign in H2, so if they are grouped together then n+2 = 1 mod k implies n = -1 mod k, which is a contradiction; similarly for m.
#Input: Partiton of expn
#Output: True if (1, n+2) or (1, m+2) are grouped together
def Group_Test_H2(r):
    if (1, n+2) in r or (n+2, 1) in r:
        return True
    if (1, m+2) in r or (m+2, 1) in r:
        return True
    return False

#Input: Partition of expn
#Output: True if any of the following are grouped together: (1, n+2), (1, m+2), (n, m+1), (n+2, m+1)
def Group_Test_h(r):
    if (1, n+2) in r or (n+2, 1) in r:
        return True
    if (1, m+2) in r or (m+2, 1) in r:
        return True
    if (n, m+1) in r or (m+1, n) in r:
        return True
    if (n+2, m+1) in r or (m+1, n+2) in r:
        return True
    return False

#Input: Partition of expn
#Output: True if (2*n + 2, m + 2) are grouped together and either (n+2, 2*n + 3) are grouped together or (1, 2*n + 3) a grouped together
def Group_Test_h2(r):
    if (2*n + 2, m+2) in r or (m + 2, 2*n + 2) in r:
        if (n + 2, 2*n + 3) in r or (2*n + 3, n + 2) in r:
            return True
        if (1, 2*n + 3) in r or (2*n + 3, 1) in r:
            return True
    return False

#Proof of Lemma 4.11

#Case 1: H_1(m,n) = 0
MN = PolynomialRing(QQ, 'm, n')
m,n = MN.gens()

#exponents in the relation H1
expn_H1 = [2+m+n, 1+m+n, 2, 1+m, 1+m, 1+m, n+1, n+1, n+1, m+n, 1, 0]

#possible partitions of 12 that could be minimal relation weights in a relation of weight 12, from Table 1: (Partition, D, list of L's).
#If D = 0, then for every list partition of expn into subsets of these sizes, one of the pieces contains two equal exponents
TableData_H1 = [(Partition([12]),0,[42,210,66]), (Partition([10,2]),0,[42,70]), (Partition([9, 3]),0,[30,42]), (Partition([8, 2, 2]),1,[30,42]), (Partition([7, 5]),0,[30,70]), (Partition([7, 3, 2]),2,[30,42]), (Partition([6, 6]),0,[30]), (Partition([6, 3, 3]),2,[30]), (Partition([6, 2, 2, 2]),2,[30]), (Partition([5, 5, 2]),2,[10]), (Partition([5, 3, 2, 2]),3,[30]), (Partition([3, 3, 3, 3]),3,[6]), (Partition([3, 3, 2, 2, 2]),3,[6]), (Partition([2, 2, 2, 2, 2, 2]),4,[2])]

for row in TableData_H1:
    p = row[0]
    D = row[1]

    #all possible list partitions of expn with sizes specified by p
    C = ListPartitions(expn_H1, p)
    
    for r in C:
        #Ratios is a list of all pairwise differences of exponents appearring in the same minimal relation in r
        Ratios = []
        for ri in r:
            for pair in Combinations(ri, 2).list():
                Ratios.append(pair[0] - pair[1])

        #None of the minimal relations have a repeated root of unity, so if 0 is a difference, then we're done
        if 0 in Ratios:
            continue

        M = matrix(ZZ, [[MN(q).coefficient(m), MN(q).coefficient(n), MN(q).subs(m=0, n=0)] for q in Ratios])
        try:
            s = M.solve_left(vector([0,0,1]))
            d = lcm([m.denominator() for m in s])
            assert d <= D
        except ValueError:
            assert Group_Test_H1(r)

#Prepare list of finitely many values of k that need to be checked
k_to_check = []
for row in TableData_H1:
    D = row[1]
    Llist = row[2]
    dlist = [1..D] #d could be anything up to D
    for d in dlist:
        for L in Llist:
            for k in (2*d*L).divisors():
                if k not in k_to_check:
                    k_to_check.append(k)

Z = PolynomialRing(QQ,'z,zn,zm')
z,zn,zm = Z.gens()
H1 = z^2*zm*zn + z*zm*zn + z^2 - 3*z*zm - 3*z*zn + zm*zn + z + 1

#Evaluate H1 directly in the kth cyclotomic field for all possible m, n
for k in k_to_check:
    K = CyclotomicField(k)
    w = K.gen()
    for n in [2..k-2]:
        for m in [2..k-2]:
            hh = H1.subs(z = w, zn = w^n, zm = w^m)
            assert hh !=0
                


#Case 2: H_2(m,n) = 0
MN = PolynomialRing(QQ, 'm, n')
m,n = MN.gens()

#exponents in the relation H2
expn_H2 = [4+m+n, 3+m+n, 3+m+n, 2+m, 2+m, 2+m, 2+n, 2+n, 2+n, 1, 1, 0]

#possible partitions of 12 that could be minimal relation weights in a relation of weight 12, from Table 1: (Partition, D, list of L's).
TableData_H2 = [(Partition([12]),0,[42,210,66]), (Partition([10,2]),0,[42,70]), (Partition([9, 3]),0,[30,42]), (Partition([8, 2, 2]),0,[30,42]), (Partition([7, 5]),0,[30,70]), (Partition([7, 3, 2]),0,[30,42]), (Partition([6, 6]),0,[30]), (Partition([6, 3, 3]),1,[30]), (Partition([6, 2, 2, 2]),1,[30]), (Partition([5, 5, 2]),1,[10]), (Partition([5, 3, 2, 2]),1,[30]), (Partition([3, 3, 3, 3]),1,[6]), (Partition([3, 3, 2, 2, 2]),2,[6]), (Partition([2, 2, 2, 2, 2, 2]),2,[2])]

for row in TableData_H2:
    p = row[0]
    D = row[1]

    #all possible list partitions of expn into subsets of sizes specified by p
    C = ListPartitions(expn_H2, p)
    
    for r in C:
        #Ratios is a list of all pairwise differences of exponents appearring in the same subset in r
        Ratios = []
        for ri in r:
            for pair in Combinations(ri, 2).list():
                Ratios.append(pair[0] - pair[1])

        #None of the minimal relations have a repeated root of unity, so if 0 is a difference, then we're done
        if 0 in Ratios:
            continue

        M = matrix(ZZ, [[MN(q).coefficient(m), MN(q).coefficient(n), MN(q).subs(m=0, n=0)] for q in Ratios])
        try:
            s = M.solve_left(vector([0,0,1]))
            d = lcm([m.denominator() for m in s])
            assert d <= D
        except ValueError:
            assert Group_Test_H2(r)


#Prepare list of finitely many values of k that need to be checked
k_to_check = []
for row in TableData_H2:
    D = row[1]
    Llist = row[2]
    dlist = [1..D] #d could be anything up to D
    for d in dlist:
        for L in Llist:
            for k in (2*d*L).divisors():
                if k not in k_to_check:
                    k_to_check.append(k)

H2 = z^4*zm*zn + 2*z^3*zm*zn - 3*z^2*zm - 3*z^2*zn + 2*z + 1

#Evaluate H2 directly in the kth cyclotomic field for all possible m, n
for k in k_to_check:
    K = CyclotomicField(k)
    w = K.gen()
    for n in [2..k-2]:
        for m in [2..k-2]:
            hh = H2.subs(z = w, zn = w^n, zm = w^m)
            assert hh !=0



#Proof of Lemma 4.12

MN = PolynomialRing(QQ, 'm, n')
m,n = MN.gens()

#exponents in the relation hmn
expn_h = [4 + m + n, 2 + m + n, 2 +2*n, 2 +2*n, 3 + 2*n, 1 + m,  2 + m, 2 + m, n, 2 + n, 3 + m + 2*n, 1]

#possible partitions of 12 that could be minimal relation weights in a relation of weight 12, from Table 1: (Partition, D, list of L's)
TableData_h = [(Partition([12]),1,[42,210,66]), (Partition([10,2]),2,[42,70]), (Partition([9, 3]),3,[30,42]), (Partition([8, 2, 2]),4,[30,42]), (Partition([7, 5]),3,[30,70]), (Partition([7, 3, 2]),6,[30,42]), (Partition([6, 6]),3,[30]), (Partition([6, 3, 3]),5,[30]), (Partition([6, 2, 2, 2]),8,[30]), (Partition([5, 5, 2]),6,[10]), (Partition([5, 3, 2, 2]),9,[30]), (Partition([3, 3, 3, 3]),8,[6]), (Partition([3, 3, 2, 2, 2]),12,[6]), (Partition([2, 2, 2, 2, 2, 2]),12,[2])]

for row in TableData_h:
    p = row[0]
    D = row[1]
    #all possible list partitions of expn into subsets of sizes specified by p
    C = ListPartitions(expn_h, p)
    
    for r in C:
        #Ratios is a list of all pairwise differences of exponents appearring in the same subset in r
        Ratios = []
        for ri in r:
            for pair in Combinations(ri, 2).list():
                Ratios.append(pair[0] - pair[1])

        #None of the minimal relations have a repeated root of unity, so if 0 is a difference, then we're done
        if 0 in Ratios:
            continue

        M = matrix(ZZ, [[q.coefficient(m), q.coefficient(n), q.subs(m=0, n=0)] for q in Ratios])
        try:
            s = M.solve_left(vector([0,0,1]))
            d = lcm([m.denominator() for m in s])
            assert d <= D
        except ValueError:
            assert pt == Partition([2, 2, 2, 2, 2, 2])
            if not Group_Test_h(r):
                assert Group_Test_h2(r)

#Direct calculations for small k
#Prepare list of finitely many values of k that need to be checked
k_to_check = []
for row in TableData_h:
    D = row[1]
    Llist = row[2]
    dlist = [1..D] #d could be anything up to D
    for d in dlist:
        for L in Llist:
            for k in (2*d*L).divisors():
                if k not in k_to_check:
                    k_to_check.append(k)

hmn = -z^4*zm*zn + z^3*zm*zn^2 + z^3*zn^2 - z^2*zm*zn - 2*z^2*zn^2 + 2*z^2*zm + z^2*zn - z*zm - z + zn

#Exceptions (k, n, m) in (1), (2), (3) of Lemma 4.12
exception_list = [(10, 2, 7), (18, 2, 14), (30, 3, 27)]
#Evaluate hmn directly in the kth cyclotomic field for all possible m, n
for k in k_to_check:
    K = CyclotomicField(k)
    w = K.gen()
    for n in [2..k-2]:
        for m in [2..k-2]:
            hh = hmn.subs(z = w, zn = w^n, zm = w^m)
            if hh == 0:
                assert (m == 2*n and n + 1 == k/2) or (k, n, m) in exception_list





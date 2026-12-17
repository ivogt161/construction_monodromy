#Proof of Lemma 4.11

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

#Input: Partition of type (2,2,2,2,2,2) of expn
#Output: True if any of the following are grouped together: (1, n+2), (1, m+2), (n, m+1), (n+2, m+1)
def Group_Test(r):
    if (1, n+2) in r or (n+2, 1) in r:
        return True
    if (1, m+2) in r or (m+2, 1) in r:
        return True
    if (n, m+1) in r or (m+1, n) in r:
        return True
    if (n+2, m+1) in r or (m+1, n+2) in r:
        return True
    return False

#Input: Partition of type (2,2,2,2,2,2) of expn
#Output: True if (2*n + 2, m + 2) are grouped together and either (n+2, 2*n + 3) are grouped together or (1, 2*n + 3) a grouped together
def Group_Test2(r):
    if (2*n + 2, m+2) in r or (m + 2, 2*n + 2) in r:
        if (n + 2, 2*n + 3) in r or (2*n + 3, n + 2) in r:
            return True
        if (1, 2*n + 3) in r or (2*n + 3, 1) in r:
            return True
    return False


m, n = ZZ['m, n'].gens()

#exponents in the relation hmn
expn = [4 + m + n, 2 + m + n, 2 +2*n, 2 +2*n, 3 + 2*n, 1 + m,  2 + m, 2 + m, n, 2 + n, 3 + m + 2*n, 1]

#possible partitions of 12 that could be minimal relation weights in a relation of weight 12, from Table 1: (Partition, D, list of L's)
TableData = [(Partition([12]),1,[42,210,66]), (Partition([10,2]),2,[42,70]), (Partition([9, 3]),3,[30,42]), (Partition([8, 2, 2]),4,[30,42]), (Partition([7, 5]),3,[30,70]), (Partition([7, 3, 2]),6,[30,42]), (Partition([6, 6]),3,[30]), (Partition([6, 3, 3]),5,[30]), (Partition([6, 2, 2, 2]),8,[30]), (Partition([5, 5, 2]),6,[10]), (Partition([5, 3, 2, 2]),9,[30]), (Partition([3, 3, 3, 3]),8,[6]), (Partition([3, 3, 2, 2, 2]),12,[6]), (Partition([2, 2, 2, 2, 2, 2]),12,[2])]


for row in TableData:
    pt = row[0]
    D = row[1]
    #all possible combinations of exponents in that relation
    C = ListPartitions(expn, pt)
    
    for r in C:
        #Ratios is a list of all pairwise differences of exponents appearring in the same minimal relation in r
        Ratios = []
        for ri in r:
            for p in Combinations(ri, 2).list():
                Ratios.append(p[0] - p[1])

        #None of the minimal relations have a repeated root of unity, so if 0 is a difference, then we're done
        if 0 in Ratios:
            #DONE!
            continue

        M = matrix(ZZ, [[q.coefficient(m), q.coefficient(n), q.subs(m=0, n=0)] for q in Ratios])
        try:
            s = M.solve_left(vector([0,0,1]))
            d = lcm([m.denominator() for m in s])
            assert d <= D
        except ValueError:
            assert pt == Partition([2, 2, 2, 2, 2, 2])
            if not Group_Test(r):
                assert Group_Test2(r)

#Direct calculations for small k
#Prepare list of finitely many values of k that need to be checked
k_to_check = []
for row in TableData:
    D = row[1]
    Llist = row[2]
    dlist = [1..D] #d could be anything up to D
    for d in dlist:
        for L in Llist:
            for k in (2*d*L).divisors():
                if k not in k_to_check:
                    k_to_check.append(k)

Z.<z,zn,zm> = PolynomialRing(QQ,'z,zn,zm')
hmn = -z^4*zm*zn + z^3*zm*zn^2 + z^3*zn^2 - z^2*zm*zn - 2*z^2*zn^2 + 2*z^2*zm + z^2*zn - z*zm - z + zn

#Exceptions (k, n, m) in (1), (2), (3) of Lemma 4.11
exception_list = [(10, 2, 7), (18, 2, 14), (30, 3, 27)]
#Evaluate hmn directly in the kth cyclotomic field for all possible m, n
for k in k_to_check:
    K.<w> = CyclotomicField(k)
    for n in [2..k-2]:
        for m in [2..k-2]:
            hh = hmn.subs(z = w, zn = w^n, zm = w^m)
            if hh == 0:
                assert (m == 2*n and n + 1 == k/2) or (k, n, m) in exception_list





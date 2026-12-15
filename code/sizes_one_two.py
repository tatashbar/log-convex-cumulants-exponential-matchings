from fractions import Fraction as Q


def a(p, m, n):
    return (Q(2,m*n)**p + Q(1,m*(n-1))**p
            + Q(1,n*(m-1))**p - Q(1,m*n)**p) / p


def defect(x, y, z):
    return y*y - x*z


assert defect(Q(1), Q(1,2), Q(1,3)) == -Q(1,12)
assert defect(*(a(j,2,2) for j in (1,2,3))) == -Q(97,3072)
assert defect(Q(49,36), Q(73,288), Q(8185,139968)) == -Q(309313,20155392)

# Separately extract the coefficients from the integrated survival moments.
f = [Q(4+4*j+j*(j+1), 4*2**j) for j in range(202)]
c = [Q(0)]
for j in range(1,202):
    c.append((j*f[j] - sum(i*c[i]*f[j-i] for i in range(1,j))) / j)
    assert c[j] == a(j,2,2)
assert all(defect(c[j-1],c[j],c[j+1]) < 0 for j in range(2,201))

# Integer-only finite verification for rectangular dimensions.
count = 0
for m in range(2,51):
    for n in range(m,51):
        L = 2*(m-1)*(n-1)
        X, Y, Z = m*(n-1), n*(m-1), L//2
        B = [L**j + X**j + Y**j - Z**j for j in range(102)]
        for p in range(2,101):
            assert p*p*B[p-1]*B[p+1] > (p*p-1)*B[p]**2, (m,n,p)
            count += 1
assert count == 121275
print(f"Exact checks passed: 201 independent 2x2 coefficients; {count} rectangular defects.")

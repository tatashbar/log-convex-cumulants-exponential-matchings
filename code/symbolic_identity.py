from sympy import symbols, cancel, prod
m,n,t = symbols('m n t')
k=3
d={(0,0):1}
for i in range(1,4):
    for j in range(i+1):
        u=n-k+i
        val=(i-j+1)*t/u*d.get((i,j-1),0)+d.get((i-1,j-1),0)
        if i!=j:
            val+=d[i-1,j]/(m-j)
            val/=1-(i-j)*t/((m-j)*u)
        d[i,j]=cancel(val)
S=(m-2)*n*(m-1)*(n-1)*m*(n-2)
PJ=(m*n-2*t)*((m-1)*n-t)*(m*(n-1)-t)
Q=prod((m-i)*(n-j)-(3-i-j)*t for i in range(3) for j in range(3-i))
assert cancel(d[3,3]*Q-S*(PJ-t*t))==0
print("Symbolic recurrence identity verified.")

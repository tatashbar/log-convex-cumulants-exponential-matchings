def check(condition):
    if not condition:
        raise AssertionError("certificate check failed")

count=0
for m in range(3,26):
    for n in range(m,26):
        M,h=m*n,(m-1)*(n-1)
        poles=[(3,1),(2*m,m-1),(2*n,n-1),(m,m-2),(M,h),(n,n-2)]
        L=1
        for _,v in poles:
            L*=v
        K=[L*u//v for u,v in poles]
        A=L*(4*M-3*m-3*n+2)//h
        B=L**2*(5*M-2*m-2*n-1)//h
        C=L**3*2*M//h
        S=[3,A,A*A-2*B]
        for i in range(3,112):
            S.append(A*S[i-1]-B*S[i-2]+C*S[i-3])
        bs=[sum(w**i for w in K)-z for i,z in enumerate(S)]
        for p in range(2,111):
            check(bs[p-1]>0 and bs[p+1]>0)
            check(p*p*bs[p-1]*bs[p+1]>(p*p-1)*bs[p]**2)
            count+=1
check(count==30084)
for p,qn,qd,d in [(24,100,147,1),(22,25,36,3),(111,8,9,None)]:
    if d is None:
        check(32*p*p*qn**(p-1)<qd**(p-1))
    else:
        check(12*p*p*qn**(p-1)<d*qd**(p-1))
    check(qn*(p+1)**2<=qd*p*p)
print(f"Small rectangle checks: {count}. Analytic tail thresholds verified.")

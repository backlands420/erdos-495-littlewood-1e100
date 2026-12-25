from decimal import Decimal, getcontext
getcontext().prec = 300
import sys
ns=[int(l.split()[1]) for l in open(sys.argv[1]) if l.startswith('N ')]
def dist(n,d):
    x=Decimal(n)*Decimal(d).sqrt(); return abs(x-x.to_integral_value())
L={n: Decimal(n)*dist(n,2)*dist(n,3) for n in ns}
print("between 1e23 and 1e30:")
for n in ns:
    if 10**23<=n<=10**30: print(n, "%.10e"%L[n])
up=[n for n in ns if n>26*10**21]
m=min(up,key=lambda n:L[n]); print("min L over S, n>2.6e22:", m, "%.10e"%L[m])
m=min([n for n in ns if n>10**23],key=lambda n:L[n]); print("min L over S, n>1e23:", m, "%.10e"%L[m])
print("L(25816376408788387726323)=%.10e"%L[25816376408788387726323])
print("all n in S with n>2.6e22 and L < L(25816..):", [n for n in up if L[n]<L[25816376408788387726323]])

# OEIS A088983 / Left to Solve oeis-a088983: search for windows k..k+5 of six consecutive integers, all with
# exactly two distinct prime factors.  Such a window contains exactly one multiple of 6, which must be N = 2^a 3^b
# (a, b >= 1).  The script enumerates all N = 2^a 3^b < 10^LIM and all six positions j of N in the window
# (k = N - j), applies a necessary test to the numbers N + d with d in {+-2, +-3, +-4} (their {2,3}-free part must be a
# prime power > 1), and for every survivor checks all six numbers exactly.  Output lines: a b j k full_check.
# Usage: python3 a088983_search.py LIM   (LIM = number of decimal digits; needs sympy)
import sys
from sympy import isprime, perfect_power, factorint
def pp(n):
    if n<=1: return False
    if isprime(n): return True
    r=perfect_power(n)
    return bool(r) and isprime(r[0])
def free23(n):
    while n%2==0: n//=2
    while n%3==0: n//=3
    return n
def omega2(n):
    return len(factorint(n))==2
LIM=int(sys.argv[1]) if len(sys.argv)>1 else 400  # decimal digits
cases={j:[d for d in range(-j,6-j) if d!=0] for j in range(6)}
out=[]
a=1
while 2**a*3<10**LIM:
    b=1
    while 2**a*3**b<10**LIM:
        N=2**a*3**b
        for j,D in cases.items():
            if N-j<1: continue
            if all(pp(free23(N+d)) for d in D if d in (-4,-3,-2,2,3,4)):
                full=all(omega2(N+d) for d in D) and omega2(N)
                out.append((a,b,j,N-j,full)); print(a,b,j,N-j,full,flush=True)
        b+=1
    a+=1

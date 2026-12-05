"""mo-234062: exact check that the literal Lean `moment` (natural-number subtraction reproduced) agrees with
reformulations R1, R3, R4 on the page mo-234062.md, plus a floating-point check on regular N-gons.

Usage:  python3 mo234062_reform.py      (needs sympy; under a minute)
Output: one line "N trial R1 R1' R3 R4" per random rational configuration (all should be True), then for
regular N-gons the largest |moment| and the variation of the circle sum (both should be ~1e-12 or less).
"""
# Independent check of the Lean statement's semantics and reformulations 1-4 (exact rational arithmetic via sympy).
import sympy as sp, random
from math import comb
def nat_sub(a,b): return a-b if a>=b else 0
def moment_lean(a,r,k,N):
    # sum_j sum_{q in range(N-k)} C(N-1,q) C(N-1,k+q) r_j^(N-1-k-q) a_j^k, with Nat subtraction
    return sum(sp.binomial(nat_sub(N,1),q)*sp.binomial(nat_sub(N,1),k+q)*r[j]**nat_sub(nat_sub(nat_sub(N,1),k),q)*a[j]**k
               for j in range(N) for q in range(nat_sub(N,k)))
def elementary(a,k):
    from itertools import combinations
    return sum(sp.prod([a[i] for i in s]) for s in combinations(range(len(a)),k))
z,w=sp.symbols('z w')
random.seed(5)
for N in range(2,6):
  m=N-1
  for trial in range(3):
    a=[sp.Rational(random.randint(-9,9),random.randint(1,5))+sp.I*sp.Rational(random.randint(-9,9),random.randint(1,5)) for _ in range(N)]
    r=[sp.expand(x*sp.conjugate(x)) for x in a]
    mom=[sp.expand(moment_lean(a,r,k,N)) for k in range(1,N)]
    # (1) coefficient of z^{m+k} in sum_j ((z+conj a_j)(1+a_j z))^m equals moment_k
    P=sp.Poly(sp.expand(sum(((z+sp.conjugate(x))*(1+x*z))**m for x in a)),z)
    c1=all(sp.simplify(P.coeff_monomial(z**(m+k))-mom[k-1])==0 for k in range(1,N))
    # (1') coefficient of z^{m-k} equals conj(moment_k)
    c1b=all(sp.simplify(P.coeff_monomial(z**(m-k))-sp.conjugate(mom[k-1]))==0 for k in range(1,N))
    # (3) frequency form: moment_k = sum_j a_j^k G_k(|a_j|^2) with G_d(rho)=sum_k C(m,k)C(m,k+d) rho^k
    G=lambda d,x: sum(comb(m,i)*comb(m,i+d)*x**i for i in range(m-d+1))
    c3=all(sp.simplify(mom[k-1]-sum(a[j]**k*G(k,r[j]) for j in range(N)))==0 for k in range(1,N))
    # (4) binary form: sum_j ((z+conj a_j w)(w+a_j z))^m coefficient of z^{m+k} w^{m-k}
    Q=sp.Poly(sp.expand(sum(((z+sp.conjugate(x)*w)*(w+x*z))**m for x in a)),z,w)
    c4=all(sp.simplify(Q.coeff_monomial(z**(m+k)*w**(m-k))-mom[k-1])==0 for k in range(1,N))
    print(N,trial,c1,c1b,c3,c4)
# (2) numeric: for a regular N-gon (exact roots) the moments vanish and circle sum is constant
import cmath
for N in range(2,8):
    m=N-1; a=[0.7*cmath.exp(2j*cmath.pi*j/N+0.3j) for j in range(N)]
    r=[abs(x)**2 for x in a]
    mom=[sum(comb(m,q)*comb(m,k+q)*r[j]**(m-k-q)*a[j]**k for j in range(N) for q in range(N-k)) for k in range(1,N)]
    vals=[sum(abs(cmath.exp(1j*t)+x.conjugate())**(2*m) for x in a) for t in [0.1*i for i in range(63)]]
    print("regular",N,max(abs(x) for x in mom),max(vals)-min(vals))
# edge cases N=0,1: hypothesis and conclusion vacuous (no k with 1<=k<N). N=2: moment_1 = a_1+a_2 = e_1.
a1,a2=sp.symbols('a1 a2')
print("N=2 moment_1:", sp.expand(moment_lean([a1,a2],[sp.Symbol('r1'),sp.Symbol('r2')],1,2)))

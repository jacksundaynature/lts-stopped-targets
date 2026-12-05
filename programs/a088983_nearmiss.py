# Factorisations of the six numbers around N = 2^a 3^b for some near-miss windows of OEIS A088983 (needs sympy).
from sympy import factorint
def show(a,b,j):
    N=2**a*3**b
    print(f"(a,b,j)=({a},{b},{j}) N=2^{a}*3^{b}")
    for d in range(-j,6-j):
        f=factorint(N+d); 
        print(f"  N{d:+d}: omega={len(f)}  ", {p:e for p,e in f.items()} if max(f)<10**12 else {p if p<10**12 else f'<{len(str(p))}-digit prime>':e for p,e in f.items()})
for t in [(64,2,3),(99,15,4),(33,9,2),(12,24,3)]: show(*t)

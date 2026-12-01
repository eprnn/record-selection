"""Exact check of the principal-angle polynomial; Python with SymPy."""
from sympy import Rational as Q, symbols, Poly, rf, factorial
w=symbols('w')
for r in (1,2,3,7,12):
 for beta in (Q(1,2),Q(1)):
    a=2*beta*r
    f=[rf(a/2,k)*rf((a+1)/2,k)/(rf(a+Q(1,2),k)*factorial(k)) for k in range(r+2)]
    # g=f^(-1/beta), from f g' = (-1/beta)g f'.
    g=[Q(1)]
    for n in range(1,r+2):
        g.append(sum(((-1/beta+1)*k-n)*f[k]*g[n-k] for k in range(1,n+1))/n)
    p=Poly(sum(g[k]*w**(r-k) for k in range(r+1)),w)
    assert p.count_roots(0,1)==r and p.gcd(p.diff()).degree()==0 and p.eval(0)*p.eval(1)!=0
    assert g[r+1]!=0
    print('r=',r,'beta=',beta,'distinct interior roots=',r,'next coefficient sign=',('+' if g[r+1]>0 else '-'))

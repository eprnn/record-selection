from pathlib import Path
import runpy
import sympy as s
src = Path(__file__).resolve().parent.parent / "companion/five-dimensions/phase3/five_regular_cad.py"
m=runpy.run_path(str(src))
x,b,c,d,e=[m[k] for k in ('x','b','c','d','e')]
F,p,de,D=m['quintic_data']()
Q=s.factor(F.subs(de,simultaneous=True))
walls=sorted(set([D,*m['factors'](s.discriminant(s.cancel(Q*D),x)),*m['factors'](s.numer(de[e]))]),key=str)
Z=m['obstruction'](p,de,D,s.S.Half)
B=s.Rational(1,5)
Zb=s.Poly(Z.subs(b,B),c).clear_denoms()[1].primitive()[1]
wb=[s.Poly(w.subs(b,B),c) for w in walls]
assert Zb.discriminant()!=0 and all(Zb.resultant(w)!=0 for w in wb)
print('Z =',Zb.as_expr())
print('pencil =',D.subs(b,B))
print('original fiber tally:',m['fiber'](B,Z,walls,Q))
rows=s.intervals([Zb,*wb],strict=True,eps=s.Rational(1,100))
for (l,h),ids in rows:
 if 0 not in ids:continue
 assert len(ids)==1
 C=(l+h)/2
 f=s.Poly(Q.subs({b:B,c:C}),x)
 print((l,h),'representative',C,'positive',f.count_roots(0,s.oo),'negative',f.count_roots(-s.oo,0))
 print('primitive quintic',f.clear_denoms()[1].primitive()[1].as_expr())

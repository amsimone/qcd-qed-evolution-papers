"""Typeset the three regular kernels from the exact ancillary exports."""
from pathlib import Path
import json
from sympy import symbols,expand,sympify,Poly,latex
x,a,b=symbols('x Z2 Z3')
out=r'''\clearpage\appendix
\section{Analytic coefficient tables}
For $X=V_q,V_g,G_A^{\rm reg}$ the following tables give the full
regular functions on $0<x<1$. Each row contributes
\[
 H_{\mathbf w}(x)\,Z\left(c_{-1}/x+c_0+c_1 x+c_2 x^2\right).
\]
Sum over all rows of the corresponding table. We use $H_{\emptyset}=1$,
$H_0=\ln x$, $H_1=-\ln(1-x)$ and $H_{-1}=\ln(1+x)$ with the first
index denoting the outermost integration. For $G_A$ add the two
distributions in the main text. All entries refer to the $2\pi$
coupling normalization.
'''
for name,label in [('quark',r'V_q'),('gluon',r'V_g'),('exact_gg',r'G_A^{\rm reg}')]:
 d=json.loads(next(Path('.').glob('incoming_photon_'+name+'*.json')).read_text())
 rows=d.get('regular_xspace_HPL') or d['P21_xspace_HPL']
 if name!='quark':out+=r'\clearpage'+'\n'
 out+=r'''\subsection[Coefficients of '''+name.replace('_',' ')+r''']{Coefficients of $'''+label+r'''$}
\begingroup\small\renewcommand{\arraystretch}{0.92}\setlength{\tabcolsep}{10pt}
\begin{longtable}{@{}llrrrr@{}}
\toprule $\mathbf w$ & $Z$ & $c_{-1}$ & $c_0$ & $c_1$ & $c_2$\\\midrule\endhead
\bottomrule\endfoot
'''
 for row in rows:
  w=','.join(map(str,row['word'])) or r'\emptyset'
  f=sympify(row['coefficient'])
  check=0
  for (i,j),p in Poly(expand(x*f),a,b).terms():
   z=latex(a**i*b**j).replace('Z_{2}',r'\zeta_2').replace('Z_{3}',r'\zeta_3')
   c=[p.coeff(x,k) for k in range(4)]
   check+=sum(t*x**(k-1)*a**i*b**j for k,t in enumerate(c))
   out+=' & '.join('$'+s+'$' for s in [w,z]+list(map(str,c)))+r'\\'+'\n'
  assert expand(f-check)==0
 out+=r'\end{longtable}\endgroup'+'\n'
Path('coefficients.tex').write_text(out)

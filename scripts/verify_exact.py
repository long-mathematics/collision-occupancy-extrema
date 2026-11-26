"""Independent exact identities and finite polynomial certificates."""
import json
import math
import re
import sys
from fractions import Fraction as F
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / '_deps'))
import sympy as S
from occupancy import fixed_law, fixed_tail, two_group_law

checks = {}
def check(group, test):
    if not test:
        raise AssertionError(group)
    checks[group] = checks.get(group, 0) + 1

def homogeneous(d, variables):
    z = [S.Integer(1)] + [S.Integer(0)] * d
    for x in variables:
        for j in range(1, d + 1):
            z[j] = S.expand(z[j] + x*z[j-1])
    return z[d]

def power_sums(m, s, b, eta):
    p = [S.Integer(3), s, s*s-2*b]
    if m >= 3:
        p.append(s**3-3*s*b+3*eta)
    for j in range(4, m+1):
        p.append(S.expand(s*p[-1]-b*p[-2]+eta*p[-3]))
    return p[:m+1]

def outside_weight(w, length, distinct):
    if distinct < 0 or distinct > len(w) or length < 0:
        return F(0)
    return fixed_law(w, length)[distinct]

def main():
    s,b,e,t = S.symbols('s b eta t')
    p = power_sums(15,s,b,e)
    gf = S.series(1/(1-s*t+b*t*t-e*t**3)**2,t,0,10).removeO()
    for j in range(16):
        target = 0 if j < 6 else j*gf.coeff(t,j-6)
        check('power_sum_curvature', S.expand(S.diff(p[j],e,2)-target)==0)

    triples = [(F(1,10),F(2,10),F(3,10)),
               (F(1,20),F(3,20),F(7,20)),
               (F(1,9),F(2,9),F(4,9))]
    for triple in triples:
        st=sum(triple);bt=sum(triple[i]*triple[j] for i in range(3) for j in range(i));et=math.prod(triple)
        # One and two outside types; each whole population sums to one.
        for w in [[1-st],[(1-st)/3,2*(1-st)/3]]:
            pop=list(triple)+w;n=len(pop)
            for m in range(0,11):
                law=fixed_law(pop,m)
                check('exact_distribution',sum(law)==1)
                for k in range(2,n+1):
                    curve=S.Integer(0);predicted=F(0)
                    ps=power_sums(m,st,bt,e)
                    cs=power_sums(m,2*st,st*st+bt,st*bt-e)
                    constant=F(0)
                    for j in range(m+1):
                        alpha=math.comb(m,j)*outside_weight(w,m-j,k-3)
                        beta=math.comb(m,j)*outside_weight(w,m-j,k-2)
                        curve+=(alpha-beta)*ps[j]-alpha*cs[j]
                        # Condition independently on outside cardinality.
                        for r in range(len(w)+1):
                            q=math.comb(m,j)*outside_weight(w,m-j,r)
                            if not q: continue
                            inside=fixed_law(triple,j)
                            constant+=q*sum(inside[max(0,k-r):])
                        if j>=6:
                            U=[v for a in triple for v in [a,a]]
                            V=[v for a in triple for v in [st-a,st-a]]
                            hu=homogeneous(j-6,U);hv=homogeneous(j-6,V)
                            predicted-=j*(beta*hu+alpha*(hv-hu))
                    check('conditioning_identity',constant==sum(law[k:]))
                    actual=S.diff(curve,e,2).subs(e,et)
                    check('curvature_identity',actual==predicted)
                    check('curvature_sign',actual<=0)
                    if k>=3 and m<=k+3:
                        check('affine_range',actual==0)
                    if k>=3 and m>=k+4:
                        check('strict_range',actual<0)

    for h,ell,a,bv in [(1,3,F(2,5),F(1,5)),(2,2,F(3,10),F(1,5)),(2,3,F(1,2),F(0))]:
        for m in range(11):
            check('two_group_recurrence',fixed_law([a]*h+[bv]*ell,m)==two_group_law(h,ell,a,bv,m))

    a,z,v=S.symbols('a b v')
    certificates=[]
    for d in range(1,6):
        A=homogeneous(d,[a,1,z]);B=homogeneous(d,[a+1,a+z,z+1]);C=homogeneous(d,[a+1,2,z+1])
        num=B+C;den=C-A
        for variable in [a,z]:
            P=S.expand(S.diff(num,variable)*den-num*S.diff(den,variable))
            polynomial=S.Poly(P.subs(z,1+v).expand(),a,v)
            check('third_tail_certificate',all(c>0 for c in polynomial.coeffs()))
            coefficients=[[list(monomial),int(coefficient)] for monomial,coefficient in polynomial.terms()]
            certificates.append({'d':d,'derivative':str(variable),'basis':'a^i (b-1)^j',
                                 'minimum_coefficient':int(min(polynomial.coeffs())),
                                 'coefficient_count':len(coefficients),'coefficients':coefficients})
    # Audit the coefficients actually printed in the manuscript, rather than
    # merely regenerating a mathematically correct but possibly different table.
    tex=(ROOT/'paper'/'fixed_sample.tex').read_text()
    tables=[]
    for block in re.findall(r'\\begin\{tabular\}\{[^}]*\}(.*?)\\end\{tabular\}',tex,re.S):
        if r'$i\backslash j$' not in block:
            continue
        rows=[]
        for line in block.splitlines():
            if re.match(r'^\s*\d+\s*&',line) and len(line.split('&'))>=8:
                rows.append([int(v.strip().rstrip('\\').strip()) for v in line.split('&')])
        if rows:tables.append(rows)
    check('printed_certificate_tables_present',len(tables)==2)
    for d,rows,scale in [(4,tables[0],1),(5,tables[1],49)]:
        A=homogeneous(d,[a,1,z]);B=homogeneous(d,[a+1,a+z,z+1]);C=homogeneous(d,[a+1,2,z+1])
        W=S.Poly(S.expand(S.diff(B+C,a)*(C-A)-(B+C)*S.diff(C-A,a)),a,z)
        for row in rows:
            for j,coefficient in enumerate(row[1:]):
                check('printed_certificate_entry',W.coeff_monomial(a**row[0]*z**j)==scale*coefficient)
    # Independent direct tail formula, including m=1 and support zeros.
    for pop in [[F(1,10),F(2,10),F(3,10),F(4,10)], [F(1,2),F(1,3),F(1,6),F(0)]]:
        n=len(pop)
        for m in range(1,11):
            formula=1+(n-2)*sum(p**m for p in pop)-sum((pop[i]+pop[j])**m for i in range(n) for j in range(i))
            check('third_tail_formula',formula==fixed_tail(pop,m,3))
    output={'checks':checks,'total_checks':sum(checks.values()),'certificates':certificates,
            'arithmetic':'Fraction and SymPy exact integers/rationals; no floating-point sign tests'}
    (ROOT/'results').mkdir(exist_ok=True)
    (ROOT/'results'/'exact_certificates.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps({'checks':checks,'total_checks':sum(checks.values()),'certificate_summary':[{k:v for k,v in c.items() if k!='coefficients'} for c in certificates]},indent=2))

if __name__=='__main__':main()

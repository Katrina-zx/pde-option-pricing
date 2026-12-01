"""Preserve quote correlations in the predictor defect; reuse certified jets."""
from pathlib import Path
import sys,json,ast,itertools,time
import numpy as np
from flint import arb,ctx
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'fyp_clean/src'))
from interval_utils import A,D,dot,mm,upper,zero,export
from higher_order4 import objective_derivative
ctx.dps=40

def multiply(p,q):
    out={}
    for a,x in p.items():
        for b,y in q.items():
            key=tuple(sorted(a+b));out[key]=out.get(key,zero())+x*y
    return out

def compute(z):
    dec=lambda a:[arb(v['ball']) for v in a]
    js=lambda a:[{ast.literal_eval(o):arb(v['ball']) for o,v in p.items()} for p in a]
    jc=js(z['center_jets']);tiles=[js(a) for a in z['box_jets']]
    R=[dec(row) for row in z['R']];M=[dec(row) for row in z['M']]
    y=dec(z['y']);delta=dec(z['delta']);d=dec(z['d']);e=dec(z['e'])
    E=[dec(row) for row in z['E']];n=len(y)
    h=[{(i,):M[k][i]*delta[i] for i in range(n)} for k in range(2)]
    polys=[];etas=[];parts=[]
    for k in range(2):
        poly={():objective_derivative(jc,y,R,(),k)}
        for degree in range(1,4):
            for inds in itertools.product(range(2),repeat=degree):
                p={():arb(1)}
                for j in inds:p=multiply(p,h[j])
                coeff=objective_derivative(jc,y,R,inds,k)/__import__('math').factorial(degree)
                for key,v in p.items():poly[key]=poly.get(key,zero())+coeff*v
        for i in range(n):
            for degree in range(3):
                for inds in itertools.product(range(2),repeat=degree):
                    p={(i,):delta[i]}
                    for j in inds:p=multiply(p,h[j])
                    coeff=sum((R[k][s]*D(jc[i],s,*inds) for s in range(2)),zero())/__import__('math').factorial(degree)
                    for key,v in p.items():poly[key]=poly.get(key,zero())-coeff*v
        rem=zero()
        for inds in itertools.product(range(2),repeat=4):
            u=max(upper(objective_derivative(jb,y,R,inds,k)) for jb in tiles)
            prod=arb(1)
            for j in inds:prod*=d[j]
            rem+=u*prod/24
        for i in range(n):
            for inds in itertools.product(range(2),repeat=3):
                v=max(upper(sum((R[k][s]*D(jb[i],s,*inds) for s in range(2)),zero())) for jb in tiles)
                prod=delta[i]
                for j in inds:prod*=d[j]
                rem+=v*prod/6
        pbound=sum((upper(v) for v in poly.values()),zero())
        etas.append((pbound+rem).upper());parts.append(dict(polynomial=export(pbound),remainder=export(rem)))
        polys.append({str(key):export(v) for key,v in poly.items()})
    Ee=[dot(row,e) for row in E];margin=[a-b-c for a,b,c in zip(e,etas,Ee)]
    out=dict(z);out.update(certified=bool(all(v>0 for v in margin) and arb(z['q']['ball'])<1),eta=[export(v) for v in etas],margin=[export(v) for v in margin],method='quote-polynomial degree three with fourth-order remainder',quote_polynomials=polys,defect_parts=parts)
    return out
if __name__=='__main__':
    path=ROOT/'fyp_clean/results/refinement_0_8_0.25.json'
    z=compute(json.loads(path.read_text()));z['source_file']=str(path.relative_to(ROOT))
    (ROOT/'fyp_step1/result.json').write_text(json.dumps(z,indent=2))
    print(json.dumps({k:z[k] for k in ['certified','q','margin','defect_parts']},indent=2))

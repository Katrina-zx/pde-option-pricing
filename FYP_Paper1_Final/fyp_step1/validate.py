from quote_polynomial import *
from online import certify_update
from core import Contracts
ctx.dps=40
z=json.loads((ROOT/'fyp_step1/result.json').read_text())
dec=lambda a:[arb(v['ball']) for v in a]
jc=[{ast.literal_eval(o):arb(v['ball']) for o,v in p.items()} for p in z['center_jets']]
R=[dec(r) for r in z['R']];M=[dec(r) for r in z['M']]
y=dec(z['y']);delta=dec(z['delta']);eta=dec(z['eta']);center=dec(z['center'])
polys=[{ast.literal_eval(o):arb(v['ball']) for o,v in p.items()} for p in z['quote_polynomials']]
rng=np.random.default_rng(20261125);checks=0
for iteration in range(100):
    t=[A(v) for v in rng.uniform(-1,1,len(y))];u=[a*b for a,b in zip(t,delta)];h=[dot(row,u) for row in M]
    for k in range(2):
        expanded=zero()
        for key,value in polys[k].items():
            term=value
            for i in key:term*=t[i]
            expanded+=term
        direct=zero()
        for degree in range(4):
            for inds in itertools.product(range(2),repeat=degree):
                term=objective_derivative(jc,y,R,inds,k)/__import__('math').factorial(degree)
                for j in inds:term*=h[j]
                direct+=term
        for i in range(len(y)):
            for degree in range(3):
                for inds in itertools.product(range(2),repeat=degree):
                    term=u[i]*sum((R[k][s]*D(jc[i],s,*inds) for s in range(2)),zero())/__import__('math').factorial(degree)
                    for j in inds:term*=h[j]
                    direct-=term
        assert expanded.overlaps(direct)
        checks+=1
from interval_utils import jets
c=Contracts(np.array(z['K']),np.array(z['T']),np.array(z['r']))
spots=[]
for sign in [[0]*len(y),[1]*len(y),[-1]*len(y),[(-1)**i for i in range(len(y))]]:
    u=[A(s)*dd for s,dd in zip(sign,delta)]
    a=[v+dot(row,u) for v,row in zip(center,M)];yy=[v+w for v,w in zip(y,u)]
    j=jets(a,c,z['model'],1,'1e-14')
    rg=[objective_derivative(j,yy,R,(),k) for k in range(2)]
    assert all(upper(v)<b for v,b in zip(rg,eta))
    spots.append([export(v) for v in rg]);print('direct spot',len(spots),flush=True)
yf=np.array([v['mid'] for v in z['y']]);df=np.array([v['mid'] for v in z['delta']]);out=dict(center_jets=z['center_jets'],box_jets=z['box_jets'])
rng=np.random.default_rng(20261121);updates=[]
for i in range(25):
    yy=np.nextafter(yf+df*(rng.choice([-1.,1.],len(y)) if i<5 else rng.uniform(-1,1,len(y))),yf)
    rr=certify_update(z,yy,out)
    if rr['certified']:
        pe=dec(rr['parameter_error']);oe=dec(rr['price_errors']);rms=(sum((v*v for v in oe),zero())/len(oe)).sqrt().upper()
        accepted=bool(all(v<A(.0002) for v in pe) and rms<A(.005))
    else:accepted=False;rms=arb('nan')
    updates.append(dict(y=yy.tolist(),certificate=rr,accepted=accepted,rms=export(rms)))
result=dict(polynomial_identity_checks=checks,direct_integral_spots=spots,updates=updates,accepted=sum(v['accepted'] for v in updates),scope='Same calibration contracts; direct checks are implementation diagnostics, not the proof')
(ROOT/'fyp_step1/validation.json').write_text(json.dumps(result,indent=2))
print('PASS',checks,'identities',len(spots),'direct checks',result['accepted'],'/25 online')

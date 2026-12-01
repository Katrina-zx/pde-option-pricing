"""Certify a floating refit if the fast predictor misses the unchanged tolerance."""
from quote_polynomial import *
from core import Contracts,fit_float
from online import certify_update
z=json.loads((ROOT/'fyp_step1/result.json').read_text())
v=json.loads((ROOT/'fyp_step1/validation.json').read_text())
c=Contracts(np.array(z['K']),np.array(z['T']),np.array(z['r']))
out=dict(center_jets=z['center_jets'],box_jets=z['box_jets'])
rows=[]
for i,row in enumerate(v['updates']):
    if row['accepted']:continue
    ref=fit_float(np.array(row['y']),c,start=row['certificate']['a'],model=z['model'])
    cert=certify_update(z,row['y'],out,candidate=ref.x)
    pe=[arb(x['ball']) for x in cert['parameter_error']]
    oe=[arb(x['ball']) for x in cert['price_errors']]
    rms=(sum((x*x for x in oe),zero())/len(oe)).sqrt().upper()
    accepted=bool(cert['certified'] and all(x<A(.0002) for x in pe) and rms<A(.005))
    rows.append(dict(index=i,certificate=cert,rms=export(rms),accepted=accepted,refit_success=bool(ref.success)))
(ROOT/'fyp_step1/fallback.json').write_text(json.dumps(rows,indent=2))
print([(r['index'],r['accepted'],r['rms']['mid'],[x['mid'] for x in r['certificate']['parameter_error']]) for r in rows])

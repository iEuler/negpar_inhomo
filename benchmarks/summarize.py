"""Usage: python summarize.py raw.csv quadrature.csv output_directory"""
import csv, sys, math, statistics as st
from pathlib import Path
from collections import defaultdict
raw, quad, output = map(Path,sys.argv[1:])
output.mkdir(exist_ok=True,parents=True)
def rows(f):
    with f.open(newline='') as handle:
        return list(csv.DictReader(handle))
def save(name,records):
    with (output/name).open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)

metrics=['m0']+[c+str(i) for c in 'xyz' for i in range(1,5)]+['speed2']
# Gaussian RMS for each observable. Speed squared is a derived diagnostic.
scale2=dict(zip(metrics,[1]+[1,3,15,105]*3+[15]))
def moment(r,k):
    if k=='speed2': return sum(float(r[c+'2']) for c in 'xyz')
    return float(r[k])
data=defaultdict(list)
for r in rows(raw): data[float(r['Adt']),r['method']].append(r)
truth={(float(r['Adt']),r['method'],int(r['nr'])):r for r in rows(quad)}
def norm(values):
    return math.sqrt(sum(x*x/scale2[k] for k,x in values.items() if k!='speed2'))
summary=[]
detail=[]
for (a,m),batch in sorted(data.items()):
    assert len(batch)==48 and len(set(b['batch'] for b in batch))==48
    q='original' if m.startswith('original') else 'TA' if m=='reference' else m
    ta=truth[a,'TA',1024]
    fine=truth[a,q,1024]
    coarse=truth[a,q,512]
    variances={}; target={}; bias={}; delta={}; errors={}
    times=[float(b['seconds'])/int(b['pairs'])*1e6 for b in batch]
    for k in metrics:
        vals=[moment(b,k) for b in batch]
        mean=st.mean(vals)
        se=st.stdev(vals)/math.sqrt(len(batch))
        target[k]=moment(ta,k)
        exact=moment(fine,k)
        bias[k]=exact-target[k]
        delta[k]=exact-moment(coarse,k)
        variances[k]=st.stdev(vals)
        errors[k]=math.sqrt(st.mean((x-target[k])**2 for x in vals))
        detail.append(dict(Adt=a,method=m,moment=k,direct_TA=target[k],integrated=exact,
            bias=bias[k],refinement_change=delta[k],sample_mean=mean,standard_error=se,
            batch_rmse=errors[k],z_vs_own_integral=(mean-exact)/se if se else 0))
    size=norm(target)
    sd=norm(variances)/size
    rel=norm(bias)/size
    def cost(goal):
        if rel>=goal:return 'bias floor'
        # Continuous exposure estimate using observed iid variance scaling.
        return st.median(times)*int(batch[0]['pairs'])*sd**2/(goal**2-rel**2)/1000
    summary.append(dict(Adt=a,method=m,batch_pairs=batch[0]['pairs'],us_per_pair=st.median(times),
        q25=st.quantiles(times)[0],q75=st.quantiles(times)[2],
        children_per_pair=sum(int(b['outputs']) for b in batch)/sum(int(b['pairs']) for b in batch),
        relative_bias=rel,relative_grid_change=norm(delta)/size,
        relative_batch_rmse=norm(errors)/size,relative_batch_sd=sd,
        mass_defect=bias['m0'],mass_batch_sd=variances['m0'],
        mass_grid_change=delta['m0'],predicted_ms_10pct=cost(.1),predicted_ms_5pct=cost(.05)))
save('summary.csv',summary)
save('moments.csv',detail)
for r in summary:
    print(*(round(v,6) if isinstance(v,float) else v for v in r.values()))
print('Largest standardized departure',max(detail,key=lambda d:abs(d['z_vs_own_integral'])))

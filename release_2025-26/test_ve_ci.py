import json, tempfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import minimize, brentq
from scipy.special import expit
from scipy.stats import chi2
p=Path(__file__).resolve().parent/'ЭВ_2025-26.ipynb'
nb=json.loads(p.read_text())
for i,c in enumerate(nb['cells']):
 if c['cell_type']=='code': compile(''.join(c['source']),f'cell{i}','exec')
ctx={}
# Run unchanged imports/config and model definitions (up to full dataset calculation).
exec(''.join(nb['cells'][1]['source']),ctx)
s=''.join(nb['cells'][5]['source']);exec(s[:s.index('groups = [')],ctx)
# Published aggregate contingency table, no original individual data.
a,b,c,e=19,845,59,3940
agg=pd.DataFrame({'cases':np.repeat([1,1,0,0],[a,b,c,e]),'svacc':np.repeat([1,0,1,0],[a,b,c,e])})
wald=ctx['ve_interval'](np.log(a*e/(b*c)),np.sqrt(sum(1/x for x in [a,b,c,e])))
prof=ctx['crude_profile'](agg,'cases',a,b,c,e)
print('Control crude VE and Wald:',wald,'profile:',prof)
assert prof[2]=='OK' and abs(prof[0]+148.3)<.3 and abs(prof[1]-13.2)<.3
# Synthetic risk, calendar and site data for verifying adjusted CI separately.
rng=np.random.default_rng(42);n=1800
z=pd.DataFrame({'age':rng.uniform(.5,95,n),'site':rng.choice([1,2,3,7,8],n),'date':pd.Timestamp('2025-09-29')+pd.to_timedelta(rng.integers(0,262,n),unit='D'),'svacc':rng.binomial(1,.17,n)})
day=(z.date-z.date.min()).dt.days
z['cases']=rng.binomial(1,expit(-1.6-.4*z.svacc+.02*(z.age-40)+.005*(day-100)+.25*(z.site==1)))
z['age_group']=pd.cut(z.age,[0,3,7,15,65,np.inf],right=False,labels=['0–2','3–6','7–14','15–64','65+'])
for nm in ['H1','H3','A','B']:
 z[nm]=np.where(z.cases==0,0,np.where(rng.random(n)<.4,1,np.nan))
w,pr=ctx['adjusted'](z,'cases',profile=True);print('Synthetic adjusted Wald',w,'profile',pr);assert pr[2]=='OK' and pr[0]<w[0]<pr[1]
# Independent likelihood minimization with scipy.optimize for same adjusted designs.
a0=(z.age-z.age.mean())/z.age.std();d0=(day-day.mean())/day.std();X=np.column_stack([np.ones(n),z.svacc,a0,d0,pd.get_dummies(z.site.astype(str),drop_first=True).to_numpy()]).astype(float);y=z.cases.to_numpy()
def nll(b,X=X,offset=0):
 eta=X@b+offset;return np.logaddexp(0,(1-2*y)*eta).sum()
def g(b,X=X,offset=0):return X.T@(expit(X@b+offset)-y)
fit=minimize(nll,np.zeros(X.shape[1]),jac=g,method='BFGS',options={'gtol':1e-8});W=np.delete(X,1,axis=1);full=fit.fun
for VE in pr[:2]:
 val=np.log1p(-VE/100); rr=minimize(lambda b:nll(b,W,X[:,1]*val),np.delete(fit.x,1),jac=lambda b:g(b,W,X[:,1]*val),method='BFGS'); lr=2*(rr.fun-full); print('Profile endpoint LR',lr); assert abs(lr-chi2.ppf(.95,1))<1e-6
# Verify zero cell gets NA profile status instead of a misleading estimate.
no=z[z.svacc==0];r=ctx['estimate'](no,'cases','zero');assert r['crude_profile_status']=='нулевая ячейка' and np.isnan(r['crude_profile_lo'])
# Full notebook run using synthetic prepared sample in a new scratch folder.
with tempfile.TemporaryDirectory() as d:
 f=Path(d)/'data_filtr_4py.csv';z.to_csv(f,index=False);ctx2={}
 for i,c in enumerate(nb['cells']):
  if c['cell_type']!='code':continue
  exec(''.join(c['source']),ctx2)
  if i==1:ctx2.update(PREPARED=f,RUN=Path(d)/'out')
 result=pd.read_csv(Path(d)/'out'/'VE.csv');print('Full notebook rows:',len(result),'crude profile OK:',(result.crude_profile_status=='OK').sum(),'adj profile OK:',(result.adj_profile_status=='OK').sum());assert len(result)==45
 for prefix in ['crude','adj']:
  good=result[result[prefix+'_profile_status']=='OK'];assert (good[prefix+'_profile_lo']<=good[prefix]).all() and (good[prefix+'_profile_hi']>=good[prefix]).all()
print('All checks passed.')

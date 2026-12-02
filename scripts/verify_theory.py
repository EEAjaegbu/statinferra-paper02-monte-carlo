"""Independent SciPy checks of theoretical benchmarks; no R runtime required.
Run from repository root: python scripts/verify_theory.py [archive] [output_dir]
Continuous order-statistic expectations are numerical, not exact symbolic results.
"""
from pathlib import Path
import sys, zipfile, functools, math
import numpy as np
import pandas as pd
from scipy import stats, integrate, special
ROOT=Path(__file__).resolve().parents[1]
archive=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'data/Full_Study_20261202_105543.zip'
out=Path(sys.argv[2]) if len(sys.argv)>2 else ROOT/'reproduced/verification'; out.mkdir(parents=True,exist_ok=True)
with zipfile.ZipFile(archive) as z:
    prefix=next(n.rsplit('/',1)[0]+'/' for n in z.namelist() if n.endswith('/03_Theoretical_References.csv'))
    pop=pd.read_csv(z.open(prefix+'01_Population_Properties.csv')); ref=pd.read_csv(z.open(prefix+'03_Theoretical_References.csv'))
N=np.nan; I=np.inf
# Independent distribution objects (geometric shifted from trials to failures).
models={ 'Normal':stats.norm(500,20), 'Bernoulli':stats.bernoulli(.12), 'Binomial':stats.binom(20,.12), 'Poisson':stats.poisson(5), 'Geometric':stats.geom(.2,loc=-1), 'Uniform':stats.uniform(0,10), 'Exponential':stats.expon(scale=5), 'Gamma':stats.gamma(2,scale=2.5), 'Student_t3':stats.t(3), 'Cauchy':stats.cauchy() }
discrete={'Bernoulli','Binomial','Poisson','Geometric'}; symmetric={'Normal','Uniform','Student_t3','Cauchy'}; probs={'Median':.5,'Q025':.025,'Q975':.975}
# Derive fourth central moments from SciPy's excess kurtosis for regular populations.
@functools.lru_cache(None)
def moments(m):
    if m=='Cauchy':return N,N,N
    if m=='Student_t3':return 0.,3.,I
    mean,var,kurt=models[m].stats(moments='mvk'); return float(mean),float(var),float((kurt+3)*var**2)
def target(m,e):
    mu,v,_=moments(m)
    return {'Mean':mu,'Variance':v,'SD':np.sqrt(v)}[e] if e not in probs else float(models[m].ppf(probs[e]))
@functools.lru_cache(None)
def order_mean(m,B,k):
    rv=models[m]; beta=stats.beta(k,B+1-k)
    value,err=integrate.quad(lambda u:rv.ppf(beta.ppf(u)),0,1,epsabs=2e-9,epsrel=2e-9,limit=1000)
    return value
checks=[]
def check(m,b,e,key,expected,actual,tol=2e-7):
    ok=np.isclose(expected,actual,rtol=tol,atol=tol,equal_nan=True)
    checks.append([m,b,e,key,expected,actual,bool(ok)])
for r in pop.itertuples():
    check(r.Model,0,r.Estimator,'True_Value',r.True_Value,target(r.Model,r.Estimator))
    if r.Model not in ['Student_t3','Cauchy']:check(r.Model,0,r.Estimator,'Fourth_Central_Moment',r.Fourth_Central_Moment,moments(r.Model)[2])
for r in ref.itertuples():
    m,B,e=r.Model,r.B,r.Estimator; rv=models[m]; mu,v,m4=moments(m); t=target(m,e)
    ex=bias=var=mse=ase=hit=N
    if np.isfinite(t):
        if e=='Mean':ex=t; var=v/B
        elif e=='Variance':ex=t; var=(m4-(B-3)/(B-1)*v*v)/B
        elif e=='SD':
            if m=='Normal':
                c4=np.sqrt(2/(B-1))*np.exp(special.gammaln(B/2)-special.gammaln((B-1)/2)); ex=np.sqrt(v)*c4; var=v*(1-c4*c4)
            elif np.isfinite(m4):ase=np.sqrt((m4-v*v)/(4*v*B))
        elif m in discrete:
            p=probs[e]; k=math.ceil(B*p); hi={'Bernoulli':1,'Binomial':20,'Poisson':150,'Geometric':500}[m]; xs=np.arange(hi+1)
            F=rv.cdf(xs); F0=rv.cdf(xs-1)
            # Order-statistic CDF via the binomial survival function, using the complementary tail for stability.
            G=stats.binom.sf(k-1,B,F); G0=stats.binom.sf(k-1,B,F0)
            S=stats.binom.cdf(k-1,B,F); S0=stats.binom.cdf(k-1,B,F0)
            mass=np.maximum(0,np.where(G0>.5,S0-S,G-G0)); bias=np.sum((xs-t)*mass); mse=np.sum((xs-t)**2*mass); ex=t+bias; var=max(0,mse-bias*bias); hit=mass[xs==t].sum()
        else:
            p=probs[e]; ase=np.sqrt(p*(1-p)/B)/rv.pdf(t)
            if e=='Median' and m in symmetric:ex=t
            else:
                h=1+(B-1)*p; k=math.floor(h+1e-10); j=math.ceil(h-1e-10); w=h-k
                ex=(1-w)*order_mean(m,B,k)+w*order_mean(m,B,j)
        if m not in discrete or e not in probs:bias=ex-t; mse=var+bias*bias
    vals={'Theory_Expected':ex,'Theory_Bias':bias,'Theory_Variance':var,'Theory_SE':np.sqrt(var),'Theory_MSE':mse,'Asymptotic_SE':ase,'Theory_Hit_Probability':hit}
    for key,val in vals.items():check(m,B,e,key,getattr(r,key),val)
c=pd.DataFrame(checks,columns=['Model','B','Estimator','Metric','Exported','Recomputed','Pass']); c.to_csv(out/'Theory_Rechecks.csv',index=False)
assert len(c)==2208 and c.Pass.all(),c[~c.Pass].to_string(index=False)
print(f'PASS: {len(c)} theoretical comparisons (includes expected missing values; tolerance 2e-7 absolute/relative).')

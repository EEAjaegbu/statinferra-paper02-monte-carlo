"""Recompute 37 empirical performance fields, convergence slopes and block diagnostics.
Run from repository root: python scripts/verify_archive.py [archive] [output_dir]
This script does not independently reproduce the theoretical-reference integration.
"""
from pathlib import Path
import sys, hashlib, zipfile
import numpy as np
import pandas as pd
from scipy.stats import binom, norm

ROOT=Path(__file__).resolve().parents[1]
archive=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'data/Full_Study_20261202_105543.zip'
out=Path(sys.argv[2]) if len(sys.argv)>2 else ROOT/'reproduced/verification'
out.mkdir(parents=True,exist_ok=True)
with zipfile.ZipFile(archive) as zf:
    assert zf.testzip() is None
    prefix=next(n.rsplit('/',1)[0]+'/' for n in zf.namelist() if n.endswith('/05_Estimator_Performance.csv'))
    def read(n): return pd.read_csv(zf.open(prefix+n))
    manifest=read('10_MD5_Manifest.csv')
    for r in manifest.itertuples(): assert hashlib.md5(zf.read(prefix+r.File)).hexdigest()==r.MD5,r.File
    raw=read('04_Experiment_Data.csv'); p=read('05_Estimator_Performance.csv'); slopes=read('06_Convergence_Rates.csv'); design=read('02_Experimental_Design.csv')
assert len(raw)==50000 and len(p)==300 and len(design)==50
assert not raw.duplicated(['Model','B','Experiment']).any()
assert (raw.groupby(['Model','B']).size()==1000).all()
assert np.isfinite(raw.iloc[:,3:].to_numpy()).all()
assert np.allclose(raw.SD**2,raw.Variance,rtol=1e-12,atol=1e-12)
assert (raw.Q025<=raw.Median).all() and (raw.Median<=raw.Q975).all()
checks=[]; z=norm.ppf(.975); nan=np.nan
for r in p.itertuples():
    x=raw.loc[(raw.Model==r.Model)&(raw.B==r.B),r.Estimator].to_numpy(); M=len(x)
    defined=r.Target_Defined; lim=r.Estimator_Moment_Order_Limit; scale=r.Error_Scale
    e=x-r.True_Value if defined else np.full(M,nan)
    ae=np.abs(e); mean=x.mean(); var=x.var(ddof=1); se=np.sqrt(var)
    bias=e.mean() if defined and lim>1 else nan
    mse=np.mean(e**2); rmse=np.sqrt(mse); mae=ae.mean()
    mc_b=se/np.sqrt(M) if defined and lim>2 else nan
    mc_v=np.std((x-mean)**2,ddof=1)/np.sqrt(M) if defined and lim>4 else nan
    mc_m=np.std(e**2,ddof=1)/np.sqrt(M) if defined and lim>4 else nan
    mc_a=np.std(ae,ddof=1)/np.sqrt(M) if defined and lim>2 else nan
    q05,q25,med,q75,q95=np.quantile(x,[.05,.25,.5,.75,.95]); ea=np.quantile(ae,[.5,.9,.95]) if defined else [nan]*3
    lo=int(binom.ppf(.025,M,.9)); hi=int(binom.ppf(.975,M,.9))+1
    errsort=np.sort(ae); qlo=(errsort[lo-1] if lo>=1 else 0) if defined else nan; qhi=(errsort[hi-1] if hi<=M else np.inf) if defined else nan
    hit=np.sum(x==r.True_Value) if r.Model in ['Bernoulli','Binomial','Poisson','Geometric'] and r.Estimator in ['Median','Q025','Q975'] else nan
    hp=hit/M; center=(hp+z*z/(2*M))/(1+z*z/M); half=z*np.sqrt(hp*(1-hp)/M+z*z/(4*M*M))/(1+z*z/M)
    d=dict(Average_Estimate_Finite_Run=mean,Empirical_Variance_Finite_Run=var,Empirical_SE_Finite_Run=se,Bias=bias,MSE_Finite_Run=mse,RMSE_Finite_Run=rmse,MAE_Finite_Run=mae,MCSE_Bias=mc_b,MCSE_Variance=mc_v,MCSE_SE=mc_v/(2*se) if se>0 else nan,MCSE_MSE=mc_m,MCSE_RMSE=mc_m/(2*rmse) if np.isfinite(rmse) and rmse>0 else nan,MCSE_MAE=mc_a,Bias_MC_Lower95=bias-z*mc_b,Bias_MC_Upper95=bias+z*mc_b,Standardised_Bias=bias/scale,Standardised_RMSE_Finite_Run=rmse/scale,Standardised_MAE_Finite_Run=mae/scale,Median_Estimate=med,Estimate_Q05=q05,Estimate_Q25=q25,Estimate_Q75=q75,Estimate_Q95=q95,Estimate_IQR=q75-q25,Estimate_Central90_Width=q95-q05,Median_Absolute_Error=ea[0],Absolute_Error_Q90=ea[1],Absolute_Error_Q95=ea[2],Absolute_Error_Q90_MC_Lower95=qlo,Absolute_Error_Q90_MC_Upper95=qhi,Standardised_Median_Absolute_Error=ea[0]/scale,Standardised_Absolute_Error_Q90=ea[1]/scale,Discrete_Exact_Hits=hit,Discrete_Hit_Proportion=hp,Hit_Wilson_Lower95=np.maximum(0,center-half),Hit_Wilson_Upper95=np.minimum(1,center+half),Bias_Discrepancy_in_MCSE=(bias-r.Theory_Bias)/mc_b if np.isfinite(r.Theory_Bias) and np.isfinite(mc_b) and mc_b>0 else nan)
    for k,v in d.items():
        exp=getattr(r,k); ok=np.isclose(exp,v,rtol=1e-8,atol=1e-8,equal_nan=True)
        checks.append([r.Model,r.B,r.Estimator,k,exp,v,bool(ok)])
c=pd.DataFrame(checks,columns=['Model','B','Estimator','Metric','Exported','Recomputed','Pass']); c.to_csv(out/'Performance_Rechecks.csv',index=False)
assert c.Pass.all() and len(c)==11100, c[~c.Pass].to_string()
sc=[]
for r in slopes.itertuples():
    d=p[(p.Model==r.Model)&(p.Estimator==r.Estimator)].sort_values('B'); y=d[r.Metric].to_numpy(); eligible=d.Target_Defined.all() and not(r.Metric=='Standardised_RMSE_Finite_Run' and (d.MSE_Status!='Finite').any())
    slope=nan
    if eligible and np.isfinite(y).all() and (y>0).all(): slope=np.polyfit(np.log(d.B),np.log(y),1)[0]
    sc.append([r.Model,r.Estimator,r.Metric,r.Exponent,slope,bool(np.isclose(r.Exponent,slope,atol=1e-8,rtol=1e-8,equal_nan=True))])
s=pd.DataFrame(sc,columns=['Model','Estimator','Metric','Exported','Recomputed','Pass']); s.to_csv(out/'Convergence_Rechecks.csv',index=False); assert s.Pass.all() and len(s)==180
v=p[p.Bias_Discrepancy_in_MCSE.abs()>1.96][['Model','B','Estimator','Bias','Theory_Bias','MCSE_Bias','Bias_Discrepancy_in_MCSE']]; v.to_csv(out/'Bias_MCSE_Outside_1_96.csv',index=False)
b=v.groupby(['Model','B']).agg(Count=('Estimator','size'),Estimators=('Estimator',lambda x:', '.join(x))).reset_index(); b.to_csv(out/'Bias_MCSE_Block_Summary.csv',index=False)
assert len(v)==10 and len(b)==7
print(f'PASS: {len(manifest)} original MD5 checks, {len(c)} performance comparisons, {len(s)} convergence exponents or expected missing values, {len(v)} bias discrepancies across {len(b)} blocks.')

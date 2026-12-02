"""Generate final Paper 02 figures and derived tables from the original R archive.
Usage: python build_final_analysis.py Full_Study_20261202_105543.zip output_directory
Dependencies: numpy, pandas, matplotlib, pypdf. No random generation or source modification.
"""
import sys, zipfile, hashlib, io, platform
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, FixedLocator, NullFormatter, PercentFormatter
from matplotlib.lines import Line2D
from matplotlib.backends.backend_pdf import PdfPages
archive=Path(sys.argv[1]); out=Path(sys.argv[2]); out.mkdir(parents=True,exist_ok=True)
figdir=out/'figures'; figdir.mkdir(exist_ok=True); tables=out/'tables'; tables.mkdir(exist_ok=True)
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    prefix=next(n.rsplit('/',1)[0]+'/' for n in z.namelist() if n.endswith('/05_Estimator_Performance.csv'))
    def read(n): return pd.read_csv(io.BytesIO(z.read(prefix+n)))
    manifest=read('10_MD5_Manifest.csv')
    for _,r in manifest.iterrows(): assert hashlib.md5(z.read(prefix+r.File)).hexdigest()==r.MD5, r.File
    p=read('05_Estimator_Performance.csv'); pop=read('01_Population_Properties.csv'); raw=read('04_Experiment_Data.csv'); slopes=read('06_Convergence_Rates.csv'); disc=read('08_Discrete_Quantile_Diagnostics.csv'); design=read('02_Experimental_Design.csv')
assert len(raw)==50000 and not raw.duplicated(['Model','B','Experiment']).any() and raw.iloc[:,3:].notna().all().all()
assert len(p)==300 and (raw.groupby(['Model','B']).size()==1000).all()
# Recompute central performance measures from experiment-level statistics.
checks=[]
for r in p.itertuples():
    x=raw.loc[(raw.Model==r.Model)&(raw.B==r.B),r.Estimator].to_numpy()
    pairs={'Average_Estimate_Finite_Run':np.mean(x),'Empirical_SE_Finite_Run':np.std(x,ddof=1),'Estimate_IQR':np.quantile(x,.75)-np.quantile(x,.25),'Estimate_Central90_Width':np.quantile(x,.95)-np.quantile(x,.05)}
    if r.Target_Defined:
        e=x-r.True_Value
        pairs.update(Bias=e.mean(),MSE_Finite_Run=np.mean(e**2),RMSE_Finite_Run=np.sqrt(np.mean(e**2)),Absolute_Error_Q90=np.quantile(abs(e),.9),Standardised_RMSE_Finite_Run=np.sqrt(np.mean(e**2))/r.Error_Scale)
    for k,v in pairs.items():
        expected=getattr(r,k); ok=np.isclose(v,expected,rtol=1e-8,atol=1e-8)
        checks.append([r.Model,r.B,r.Estimator,k,expected,v,ok]); assert ok,(r.Model,r.B,r.Estimator,k,v,expected)
pd.DataFrame(checks,columns=['Model','B','Estimator','Metric','Exported','Recomputed','Pass']).to_csv(tables/'Final_Analysis_Rechecks.csv',index=False)
models=['Normal','Bernoulli','Binomial','Poisson','Geometric','Uniform','Exponential','Gamma','Student_t3','Cauchy']; labels={'Student_t3':'Student t (3 df)','Q025':'2.5% quantile','Q975':'97.5% quantile','SD':'Standard deviation'}
lab=lambda x:labels.get(x,x)
B=[100,500,1000,5000,10000]; est=['Mean','Variance','SD','Median','Q025','Q975']
navy='#1B365D'; teal='#007F78'; gold='#C17C21'; purple='#7055A3'; grey='#64748B'; red='#B44952'; colors=[navy,teal,gold,purple,red,'#3975A7','#487A3F','#A06589','#61574B']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelsize':10,'axes.titlesize':11,'axes.titleweight':'bold','axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'axes.axisbelow':True,'grid.color':'#DDE4EC','grid.linewidth':.65,'axes.edgecolor':'#8290A0','xtick.color':'#304052','ytick.color':'#304052','text.color':'#20324A','axes.labelcolor':'#20324A','pdf.fonttype':42,'savefig.facecolor':'white','legend.frameon':False})
fmt=FuncFormatter(lambda x,pos:f'{x:,.0f}')
def xB(ax):
    ax.set_xscale('log'); ax.xaxis.set_major_locator(FixedLocator(B)); ax.xaxis.set_major_formatter(fmt); ax.xaxis.set_minor_formatter(NullFormatter()); ax.set_xlim(85,11700); ax.set_xlabel('Observations per experiment (B)')
def save(fig,name):
    fig.savefig(figdir/(name+'.png'),dpi=300,bbox_inches='tight',pad_inches=.13)
    fig.savefig(figdir/(name+'.pdf'),bbox_inches='tight',pad_inches=.13)
    plt.close(fig)
def head(fig,title,sub):
    fig.suptitle(title,fontsize=15,fontweight='bold',x=.075,ha='left',y=.99,color=navy)
    fig.text(.075,.90,sub,fontsize=9,color=grey,ha='left')
def group(model,estimator): return p[(p.Model==model)&(p.Estimator==estimator)].sort_values('B')
# Fig 1: exact mean benchmark; ratio retains interpretable deviations.
mean=p[(p.Estimator=='Mean') & (p.MSE_Status=='Finite')].copy(); mean['Theoretical_Standardised_RMSE']=1/np.sqrt(mean.B); mean['Empirical_to_Theory_RMSE']=mean.Standardised_RMSE_Finite_Run/mean.Theoretical_Standardised_RMSE
mean['SE_Ratio']=mean.Empirical_SE_Finite_Run/mean.Theory_SE
mean.to_csv(tables/'Table_01_Mean_Precision.csv',index=False)
fig,ax=plt.subplots(figsize=(8.5,4.6)); fig.subplots_adjust(top=.83,bottom=.16,left=.11,right=.76); head(fig,'Mean estimation follows a common precision law','Nine finite-variance models; 1,000 experiments per configuration')
for i,m in enumerate(models[:-1]):
    q=mean[mean.Model==m].sort_values('B'); ax.plot(q.B,q.Empirical_to_Theory_RMSE,marker=['o','s','^','D','v','P','X','<','>'][i],ms=4.3,lw=1.35,color=colors[i],label=lab(m),alpha=.92)
ax.axhline(1,color='#303030',ls='--',lw=1.2); xB(ax); ax.set_ylabel('Empirical RMSE / exact RMSE'); ax.legend(loc='center left',bbox_to_anchor=(1.02,.5),fontsize=8.4); save(fig,'Figure_01_Mean_Precision')
# Fig 2: kurtosis as the explanatory variable; plot root-B-scaled errors.
v=p[(p.Estimator=='Variance')&(p.MSE_Status=='Finite')].merge(pop[pop.Estimator=='Variance'][['Model','Fourth_Central_Moment']],on='Model'); v['Kurtosis']=v.Fourth_Central_Moment/v.True_Value**2; v['Exact_Standardised_RMSE']=np.sqrt(v.Theory_MSE)/v.Error_Scale; v['Root_B_Scaled_RMSE']=np.sqrt(v.B)*v.Standardised_RMSE_Finite_Run; v.to_csv(tables/'Table_02_Variance_Kurtosis.csv',index=False)
fig,axs=plt.subplots(1,2,figsize=(9.3,4.5),sharey=True); fig.subplots_adjust(top=.79,bottom=.17,left=.105,right=.97,wspace=.16); head(fig,'Kurtosis explains variance-estimation precision','Eight finite-fourth-moment models; exact finite-sample benchmark')
for ax,b in zip(axs,[100,10000]):
    q=v[v.B==b]; k=np.linspace(1.65,9.3,250); ax.plot(k,np.sqrt(k-(b-3)/(b-1)),color=grey,ls='--',lw=1.5,label='Exact theory');
    for i,m in enumerate(models[:8]):
        z=q[q.Model==m].iloc[0]; ax.scatter(z.Kurtosis,z.Root_B_Scaled_RMSE,c=colors[i],marker=['o','s','^','D','v','P','X','<'][i],s=43,label=m,zorder=4)
    ax.set_title(f'B = {b:,}'); ax.set_xlabel('Population Pearson kurtosis'); ax.set_xticks([2,4,6,8]); ax.set_xlim(1.4,9.6)
axs[0].set_ylabel(r'$\sqrt{B}$ × standardised RMSE'); handles,ls=axs[0].get_legend_handles_labels(); fig.legend(handles,ls,loc='lower center',ncol=5,fontsize=8,bbox_to_anchor=(.53,-.025)); save(fig,'Figure_02_Variance_Kurtosis')
# Fig 3 continuous quantile bias: two representative models, signed bias and numerical expectations.
q=p[(p.Model.isin(['Normal','Uniform','Exponential','Gamma','Student_t3','Cauchy'])) & (p.Estimator.isin(['Q025','Median','Q975']))].copy(); q['Theory_Standardised_Bias']=q.Theory_Bias/q.Error_Scale; q['MC_Lower_Scaled']=q.Bias_MC_Lower95/q.Error_Scale; q['MC_Upper_Scaled']=q.Bias_MC_Upper95/q.Error_Scale; q.to_csv(tables/'Table_03_Continuous_Quantile_Bias.csv',index=False)
fig,axs=plt.subplots(1,2,figsize=(9.5,4.8)); fig.subplots_adjust(top=.79,bottom=.20,left=.10,right=.97,wspace=.29); head(fig,'Finite-sample bias of continuous extreme quantiles','Type 7 sample quantiles; points and 95% Monte Carlo intervals versus numerical theory')
for ax,m in zip(axs,['Normal','Exponential']):
    for e,col,mark in [('Q025',teal,'o'),('Q975',purple,'s')]:
        z=q[(q.Model==m)&(q.Estimator==e)].sort_values('B'); y=z.Standardised_Bias.to_numpy(); lo=z.MC_Lower_Scaled.to_numpy(); hi=z.MC_Upper_Scaled.to_numpy(); ax.errorbar(z.B,y,yerr=[y-lo,hi-y],fmt=mark,color=col,ms=5,capsize=3,lw=1.3,label=lab(e)+' empirical'); ax.plot(z.B,z.Theory_Standardised_Bias,ls='--',color=col,lw=1.7,label=lab(e)+' theory')
    ax.axhline(0,color=grey,lw=.8); xB(ax); ax.set_title(m); ax.set_ylabel('Bias / population SD')
h,l=axs[0].get_legend_handles_labels(); fig.legend(h,l,loc='lower center',ncol=2,fontsize=8.5,bbox_to_anchor=(.53,.005)); save(fig,'Figure_03_Continuous_Quantile_Bias')
# Fig 4 discrete upper quantile hit probability; exact probabilities, Wilson intervals.
disc.to_csv(tables/'Table_04_Discrete_Quantile_Recovery.csv',index=False)
fig,axs=plt.subplots(2,2,figsize=(9,6.4),sharex=True,sharey=True); fig.subplots_adjust(top=.84,bottom=.14,left=.10,right=.97,hspace=.32,wspace=.13); head(fig,'Discrete upper quantile recovery is model dependent','Type 1 estimator of the 97.5% quantile; Wilson 95% Monte Carlo intervals')
for ax,m in zip(axs.flat,['Bernoulli','Binomial','Poisson','Geometric']):
    z=disc[(disc.Model==m)&(disc.Estimator=='Q975')].sort_values('B'); y=z.Discrete_Hit_Proportion.to_numpy(); ax.errorbar(z.B,y,yerr=[y-z.Hit_Wilson_Lower95,z.Hit_Wilson_Upper95-y],fmt='o',color=navy,capsize=3,ms=4.5,label='Empirical'); ax.plot(z.B,z.Theory_Hit_Probability,color=gold,ls='--',lw=1.8,label='Exact theory'); ax.set_title(f'{m} (target = {z.True_Value.iloc[0]:g})'); xB(ax); ax.set_ylim(-.03,1.05); ax.yaxis.set_major_formatter(PercentFormatter(1));
for ax in axs[0]: ax.set_xlabel('')
for ax in axs[:,0]: ax.set_ylabel('Exact-target recovery')
h,l=axs[0,0].get_legend_handles_labels(); fig.legend(h,l,loc='lower center',ncol=2,bbox_to_anchor=(.53,.008)); save(fig,'Figure_04_Discrete_Quantile_Recovery')
# Fig 5: Cauchy dispersion; t3 sample variance robust error vs descriptive MSE in separate panels.
heavy=p[p.Model.isin(['Student_t3','Cauchy'])].copy(); heavy.to_csv(tables/'Table_05_Heavy_Tail_Diagnostics.csv',index=False)
fig,axs=plt.subplots(1,3,figsize=(12,4.3)); fig.subplots_adjust(top=.79,bottom=.19,left=.075,right=.98,wspace=.39); head(fig,'Heavy tails require different performance diagnostics','Cauchy: dispersion, not moment-target accuracy; Student t (3 df): variance target = 3')
ax=axs[0]
for e,c,mark in [('Mean',navy,'o'),('Median',teal,'s')]:
    z=group('Cauchy',e); ax.plot(z.B,z.Estimate_IQR,marker=mark,color=c,label=e,lw=1.8)
ax.axhline(2,color=gold,ls='--',label='Exact mean IQR'); ax.set_yscale('log'); xB(ax); ax.set_title('A. Cauchy dispersion'); ax.set_ylabel('Estimator IQR (log scale)'); ax.legend(fontsize=8,loc='lower left')
z=group('Student_t3','Variance'); ax=axs[1]; y=z.Absolute_Error_Q90.to_numpy(); ax.errorbar(z.B,y,yerr=[y-z.Absolute_Error_Q90_MC_Lower95,z.Absolute_Error_Q90_MC_Upper95-y],fmt='o-',color=teal,capsize=3,lw=1.7); xB(ax); ax.set_title('B. Student t robust error'); ax.set_ylabel('90th percentile of absolute error');
ax=axs[2]; ax.plot(z.B,z.MSE_Finite_Run,'o-',color=red,lw=1.7); xB(ax); ax.set_title('C. Student t squared error'); ax.set_ylabel('Finite-run empirical MSE'); ax.text(.96,.94,'Theoretical MSE = ∞',transform=ax.transAxes,ha='right',va='top',fontsize=8.5,color=red);
for ax in axs: ax.xaxis.set_major_locator(FixedLocator([100,1000,10000]))
save(fig,'Figure_05_Heavy_Tail_Diagnostics')
# Fig 6: compare robust Q90 exponents for Normal and t3; show RMSE in separate supplement table.
slopes.to_csv(tables/'Table_06_Convergence_Rates.csv',index=False)
fig,ax=plt.subplots(figsize=(8.1,4.8)); fig.subplots_adjust(top=.81,bottom=.15,left=.25,right=.95); head(fig,'Heavy-tailed moment estimators show slower error reduction','Descriptive slopes of log standardised 90th-percentile absolute error versus log B')
for i,(m,c,marker) in enumerate([('Normal',navy,'o'),('Student_t3',red,'s')]):
    z=slopes[(slopes.Model==m)&(slopes.Metric=='Standardised_Absolute_Error_Q90')].set_index('Estimator').loc[est]; ax.scatter(z.Exponent,np.arange(6)+(i-.5)*.22,s=52,c=c,marker=marker,label=lab(m),zorder=4)
ax.axvline(-.5,ls='--',color=grey,label='Root-B reference'); ax.set_yticks(np.arange(6),[lab(e) for e in est]); ax.invert_yaxis(); ax.set_xlabel('Empirical convergence exponent'); ax.set_xlim(-.56,-.24); ax.legend(loc='lower right',fontsize=8.5); save(fig,'Figure_06_Convergence_Rates')
# Fig 7: bias discrepancy diagnostics, non-coverage interpretation.
valid=p[p.Bias_Discrepancy_in_MCSE.notna()].copy(); valid.to_csv(tables/'Table_07_Bias_MCSE_Diagnostics.csv',index=False)
fig,ax=plt.subplots(figsize=(8.6,4.9)); fig.subplots_adjust(top=.82,bottom=.24,left=.24,right=.96); head(fig,'Monte Carlo uncertainty in bias assessment','207 evaluable comparisons; descriptive diagnostics, not a coverage study')
for i,m in enumerate(models):
    z=valid[valid.Model==m].sort_values(['B','Estimator']); y=i+np.linspace(-.26,.26,len(z)); x=z.Bias_Discrepancy_in_MCSE.to_numpy(); mask=np.abs(x)>1.96; ax.scatter(x[~mask],y[~mask],color=navy,s=15,alpha=.75); ax.scatter(x[mask],y[mask],color=red,marker='D',s=25)
ax.axvspan(-1.96,1.96,color='#DCEFEB',alpha=.6,zorder=0); ax.axvline(0,color=grey,lw=.9); ax.axvline(-1.96,color=grey,ls='--',lw=.9); ax.axvline(1.96,color=grey,ls='--',lw=.9); ax.set_yticks(range(10),[lab(m) for m in models]); ax.invert_yaxis(); ax.set_xlabel('Empirical minus theoretical bias / estimated MCSE'); ax.legend(handles=[Line2D([],[],marker='o',ls='',color=navy,label='Within ±1.96'),Line2D([],[],marker='D',ls='',color=red,label='Outside ±1.96')],loc='upper center',bbox_to_anchor=(.5,-.23),ncol=2,fontsize=8); save(fig,'Figure_07_Bias_MCSE')
# Supplement: all 300 performance rows and model-level summaries, no imputations.
p.to_csv(tables/'Supplement_All_300_Performance_Records.csv',index=False)
# finite MSE slopes heatmap with missing values labelled; positive slopes preserved.
mat=slopes[slopes.Metric=='Standardised_RMSE_Finite_Run'].pivot(index='Model',columns='Estimator',values='Exponent').reindex(index=models,columns=est)
fig,ax=plt.subplots(figsize=(8.1,5.1)); fig.subplots_adjust(top=.83,bottom=.15,left=.23,right=.93); head(fig,'Supplement: finite-MSE convergence exponents','Blank cells indicate an unfitted slope, not zero error or zero convergence')
from matplotlib.colors import TwoSlopeNorm
cmap=plt.get_cmap('RdBu_r').copy(); cmap.set_bad('#ECEFF2'); im=ax.imshow(mat.to_numpy(),cmap=cmap,norm=TwoSlopeNorm(vmin=min(-1.4,np.nanmin(mat.to_numpy())-.01),vcenter=-.5,vmax=max(.2,np.nanmax(mat.to_numpy())+.01)),aspect='auto'); ax.grid(False)
ax.set_xticks(range(6),['Mean','Variance','SD','Median','Q 2.5%','Q 97.5%']); ax.set_yticks(range(10),[lab(m) for m in models]);
for i in range(10):
    for j in range(6):
        a=mat.iloc[i,j]; ax.text(j,i,'—' if np.isnan(a) else f'{a:.3f}',ha='center',va='center',fontsize=8,color='white' if np.isfinite(a) and (a<-.9 or a>-.03) else '#20324A')
fig.colorbar(im,ax=ax,fraction=.036,pad=.03,label='Fitted exponent'); save(fig,'Supplement_Figure_S1_RMSE_Slopes')
# Save all principal and supplementary plots in a convenient combined PDF via pypdf.
from pypdf import PdfWriter
writer=PdfWriter()
for f in sorted(figdir.glob('*.pdf')): writer.append(f)
writer.write(out/'Paper02_Figure_Atlas.pdf')
(out/'analysis_environment.txt').write_text(f'Python {platform.python_version()}\nnumpy {np.__version__}\npandas {pd.__version__}\nmatplotlib {matplotlib.__version__}\nInput archive SHA256: {hashlib.sha256(archive.read_bytes()).hexdigest()}\nVerified original archive MD5 entries: {len(manifest)}\nRecomputed numerical entries: {len(checks)}\n',encoding='utf-8')
print('checks',len(checks),'manifest',len(manifest),'plots',len(list(figdir.glob('*.png'))))
print('mean RMSE ratio min max',mean.Empirical_to_Theory_RMSE.min(),mean.Empirical_to_Theory_RMSE.max()); print('mean SE ratio',mean.SE_Ratio.min(),mean.SE_Ratio.max()); print('variance ratios', (v.Standardised_RMSE_Finite_Run/v.Exact_Standardised_RMSE).agg(['min','max'])); print('outside',len(valid), (valid.Bias_Discrepancy_in_MCSE.abs()>1.96).sum()); print('kurtosis',v[v.B==100][['Model','Kurtosis','Exact_Standardised_RMSE','Standardised_RMSE_Finite_Run']].to_string(index=False)); print('quantile bias',q[(q.B==100)&q.Model.isin(['Normal','Exponential'])][['Model','Estimator','Bias','Theory_Bias','MCSE_Bias']].to_string(index=False))

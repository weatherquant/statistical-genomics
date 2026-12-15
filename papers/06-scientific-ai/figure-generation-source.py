from pathlib import Path
import shutil,re,numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path('/mnt/data/publication-v02'); shutil.copytree('/mnt/data/publication',p,dirs_exist_ok=True); (p/'figures').mkdir(exist_ok=True)
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':150,'axes.grid':True,'grid.alpha':.18})
def save(name):
 plt.tight_layout();plt.savefig(p/'figures'/f'{name}.png',bbox_inches='tight',dpi=180);plt.close()
def fig(name,cap):return f'\n\n![{cap}](figures/{name}.png){{width="100%"}}\n\n'
def diagram(name,labels):
 f,a=plt.subplots(figsize=(10,2.2));a.axis('off'); xs=np.linspace(.10,.90,len(labels));
 for i,(x,l) in enumerate(zip(xs,labels)):
  a.text(x,.5,l,ha='center',va='center',transform=a.transAxes,bbox=dict(boxstyle='round,pad=.65',fc='#edf3f6',ec='#54758a'),fontsize=10)
  if i: a.annotate('',xy=(x-.095,.5),xytext=(xs[i-1]+.095,.5),xycoords='axes fraction',arrowprops=dict(arrowstyle='->',color='#54758a'))
 save(name)
diagram('workflow',['Scientific\nquestion','Measurement\nmodel','Identification\nand estimation','Experimental\nallocation','Verified\nclaim'])
diagram('revelation',['Deposited\nE-values','Invert log\ntransformation','Relative profiles\n(all cells)','Reveal selected\ncell scales','Compare with\nfull reference'])
diagram('estimator',['Pilot scales\nobserved','Predict scales\nfor remainder','Random residual\ncorrection','Calibrated\nmean estimate'])
diagram('next',['AI proposes\nmodels and aims','Human approves\nassumptions','Solver selects\nmeasurements','Verifier checks\nclaims'])
plt.figure(figsize=(8,4)); x=np.arange(2);plt.bar(x,[50,100],label='Gene A');plt.bar(x,[50,100],bottom=[50,100],label='Other RNA');plt.xticks(x,['Before','After']);plt.ylabel('Illustrative absolute abundance');plt.legend();plt.text(.5,150,'Same relative fraction: 50%',ha='center');save('scale')
plt.figure(figsize=(8,4));plt.plot([-1,1],[-1.2,.8]);plt.axhline(0,color='grey');plt.xlabel('Unknown global log-scale change');plt.ylabel('Absolute gene log-fold change');plt.title('Illustrative: relative log-fold change = −0.2');save('identification')
groups=['Control','Cele 2h','Cele 16h','Pac 16h','Pac 48h','Combined'];med=np.array([1513802.4,895358.2,527546.2,763381.2,973445,2123959.7]);plt.figure(figsize=(9,4));plt.bar(groups,med/med[0]);plt.axhline(1,color='grey',ls='--');plt.ylabel('Median scale / control median');save('groups')
b=[12,24,48,96,192]; random=[64.00658,70.21944,75.83496,83.11315,90.47614]; group=[72.88189,76.95829,81.88456,88.53838,94.34348]; model=[72.88189,79.09538,86.01288,92.41530,96.75031]
for name,ys,ylabel in [('recovery',[random,group,model],'Reference effects recovered (%)'),('errors',[[19.94572,15.55342,9.87921,4.494708,.940489],[7.368752,6.016829,3.629204,1.323315,.1021697],[7.368752,5.228791,2.20799,.4172196,.009367466]],'Opposite-direction contrasts (%)')]:
 plt.figure(figsize=(8,4));
 for y,l in zip(ys,['Direct random','Group scale','Model assisted']):plt.plot(b,y,'o-',label=l)
 if name=='errors':plt.yscale('log')
 plt.xlabel('Revealed cell scales');plt.ylabel(ylabel);plt.legend();save(name)
plt.figure(figsize=(8,4));plt.plot([0,12,24,48,96,192],[15.38285,20.91406,15.20296,9.634485,4.561589,.9396855],'o-');plt.xlabel('Revealed cell scales');plt.ylabel('Opposite-direction contrasts (%)');save('partial')
plt.figure(figsize=(8,4));plt.plot([48,96,192],[86.65748,92.01823,95.99986],'o-',label='Point estimates');plt.plot([48,96,192],[17.66539,46.44835,71.35197],'o-',label='Guarded');plt.xlabel('Revealed cell scales');plt.ylabel('Reference effects recovered (%)');plt.legend();save('guard')
d=pd.read_csv(p/'ai-evaluation.csv'); d=d[d.valid==True]; order=['balanced','residual','target','AI_basic','AI_informed','AI_verified']; labels=['Balanced','Residual','Target-aware','AI basic','AI informed','AI verified'];
plt.figure(figsize=(9,4));
for j,budget in enumerate([96,192]):
 z=d[d.budget==budget].groupby('method').guarded_recovery.mean().reindex(order);plt.bar(np.arange(6)+(j-.5)*.36,z*100,width=.36,label=str(budget))
plt.xticks(range(6),labels,rotation=15);plt.ylabel('Guarded recovery (%)');plt.legend(title='Budget');save('ai')
plt.figure(figsize=(9,4));
for budget,marker in [(96,'o'),(192,'s')]:
 z=d[d.budget==budget].groupby('method')[['guarded_error','guarded_recovery']].mean();
 for k,l in zip(order,labels):plt.scatter(z.loc[k,'guarded_error']*100,z.loc[k,'guarded_recovery']*100,marker=marker,label=l if budget==96 else None)
plt.xlabel('Error among reported classifications (%)');plt.ylabel('Guarded recovery (%)');plt.legend(ncol=2,fontsize=9);plt.title('Circles: 96 scales; squares: 192 scales');save('frontier')
plt.figure(figsize=(9,4));base=d[d.method=='target'][['budget','replicate','guarded_recovery']];m=d.merge(base,on=['budget','replicate'],suffixes=('','_target'));m['delta']=100*(m.guarded_recovery-m.guarded_recovery_target);arr=[];labs=[]
for budget in [96,192]:
 for k,l in zip(order[3:],labels[3:]):arr.append(m[(m.budget==budget)&(m.method==k)].delta);labs.append(f'{l}\n{budget}')
plt.boxplot(arr,labels=labs);plt.axhline(0,color='grey',ls='--');plt.ylabel('Guarded recovery difference (pp)');save('paired')
s=(p/'index.qmd').read_text();s=s.replace('number-sections: true','number-sections: false').replace('version 0.1','version 0.2');s=re.sub(r'^(#{2,3}) \d+(?:\.\d+)?\.?(?: )',r'\1 ',s,flags=re.M)
a=s.index('Artificial intelligence can assist');e=s.index('\n## Research question',a);s=s[:a]+'''A scientific agent can execute an analysis correctly and still answer the wrong question. We investigate how to separate scientific formulation, identification, estimation, experimental allocation and claim verification. Exploratory language-model benchmarks reveal errors in estimand selection, measurement equations and scientific explanations. A retrospective ovarian cancer transcriptomics study then tests how selectively revealing calibration information changes the recovery of biological effects. Model-assisted estimation improves information efficiency; uncertainty-aware reporting reduces severe directional errors but sacrifices recovery. The tested language-model allocation policies do not outperform the deterministic target-aware comparator. These findings motivate an architecture in which AI assists open-ended formulation while executable mathematics governs well-specified inference and optimisation. The evidence is exploratory, conditional on a reconstructed reference, and does not establish prospective laboratory savings or general AI inferiority.
'''+s[e:]
s=s.replace('## Relationship to prior research',fig('workflow','Conceptual architecture. The components were developed separately; this is not a claim of end-to-end validation.')+'## Relationship to prior research')
s=s.replace('For observation model', 'Consider a cell whose entire RNA abundance doubles. Its relative expression profile need not change at all. A sequencing analysis that observes only fractions cannot distinguish these states without further information. This is a property of the observation model, not a shortcoming of a particular algorithm.'+fig('scale','Illustrative counterexample: absolute abundance doubles while relative fractions remain unchanged.')+fig('identification','Illustrative identified family: a fixed relative change is compatible with both absolute increases and decreases as the unknown scale varies.')+'For observation model')
s=s.replace('### Information-revelation design',fig('groups','Observed median reconstructed scales, normalised to the control median. Values transcribed from the executed reconstruction audit; not independent absolute RNA measurements.')+'### Information-revelation design')
s=s.replace('### Model-assisted estimation',fig('revelation','Retrospective information revelation. The reference remains withheld from allocation decisions; both representations originate from the same processed matrix.')+'### Model-assisted estimation')
s=s.replace('### Allocation and reporting',fig('estimator','Conditional design-unbiased estimation of group means: pilot predictions are fixed before the random correction sample is drawn.')+'### Allocation and reporting')
a=s.index('| Budget | Direct random');e=s.index('### Allocation and uncertainty',a);s=s[:a]+fig('recovery','Recovery by estimator at matched calibration budgets. Development means transcribed from the executed benchmark.')+fig('errors','Opposite-direction errors across the same estimator comparison; logarithmic vertical scale. Denominator: all eligible contrasts.')+'''The improvement arises from exploiting relative profiles already observed for the entire finite population. At intermediate budgets the model-assisted estimator exceeds direct random recovery at twice the budget. This is not evidence of equivalent laboratory savings. At the smallest budget it reduces to the group-scale estimator, and some estimates are unavailable.

A more surprising finding emerged in the earlier benchmark: revealing a small calibration sample increased recovery while also increasing severe direction errors. This is precisely why a scientific system should not convert every point estimate into a reported conclusion.'''+fig('partial','Earlier random-sampling benchmark: partial calibration can initially increase opposite-direction errors. Development means from console output.')+s[e:]
a=s.index('| Budget | Balanced point');e=s.index('### Live AI allocation',a);s=s[:a]+fig('guard','Balanced allocation: the recovery cost of approximate uncertainty checks. Development means from the adaptive benchmark.')+'''The reporting rule sharply suppresses opposite-direction errors but withholds many otherwise correct point classifications. The target-aware strategy modestly improves guarded recovery, not point recovery. At the smallest adaptive budget the minimum sample constraints leave no allocation freedom. A comparison of error rates without recovery would reward indiscriminate abstention.

'''+s[e:]
a=s.index('| Budget | Method | Valid');e=s.index('Target-aware allocation has',a);s=s[:a]+fig('ai','Mean guarded recovery from archived evaluation records. Invalid unverified plans are excluded; verified fallback retains all scenarios.')+fig('frontier','Risk–recovery comparison from valid evaluation records. Lower reported error and higher recovery are desirable; the plotted methods need not dominate one another.')+fig('paired','Paired differences against target-aware allocation on common valid scenarios. Boxes describe variation across retrospective sampling scenarios, not biological confidence intervals.')+s[e:]
s=s.replace('## Transfer to other scientific domains',fig('next','Proposed next iteration: delegate numerical decisions to a solver, not to unconstrained language generation. This architecture remains to be evaluated.')+'## Transfer to other scientific domains');s=s.replace('section 10','Limitations');(p/'index.qmd').write_text(s);(p/'README.md').write_text('Render index.qmd with Quarto. Figures are pre-rendered PNGs; no R packages needed for rendering. Earlier benchmark figures use console-transcribed means; final AI plots use ai-evaluation.csv. audit.R reproduces final allocation tables. Literature and external validation remain outstanding. No remote publication performed.\n');shutil.copy('/tmp/revise.py',p/'figure-generation-source.py');shutil.make_archive('/mnt/data/genomic-ai-publication-v02','zip',p)

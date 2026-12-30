"""VERIFICATION SCRIPT. The final (authoritative) analysis is nhanes_survey_analysis.R.
NHANES 2017-March 2020: weekday-weekend sleep midpoint difference and untreated caries, ages 20-39.
Usage: python nhanes_analysis.py FOLDER   (FOLDER holds P_DEMO, P_SLQ, P_OHXDEN, P_OHQ, P_SMQ, P_DR1TOT, P_OCQ .xpt
files from https://wwwn.cdc.gov/nchs/nhanes/ ). Needs numpy, pandas, scipy."""
import sys, os, numpy as np, pandas as pd
from scipy import stats
FILES=['P_DEMO','P_SLQ','P_OHXDEN','P_OHQ','P_SMQ','P_DR1TOT','P_OCQ']
TEETH=[f'{t:02d}' for t in list(range(2,16))+list(range(18,32))]
def hrs(s):
    s=s.map(lambda v: v.decode() if isinstance(v,bytes) else v).astype('string').str.strip()
    ok=s.str.fullmatch(r'([01]\d|2[0-3]):[0-5]\d').fillna(False).astype(bool); s=s.where(ok)
    return pd.to_numeric(s.str[:2]).astype(float)+pd.to_numeric(s.str[3:5]).astype(float)/60
wrap=lambda d:(d+12)%24-12
def derive(T):
    d=T['P_DEMO'].copy()
    for f in FILES[1:]:
        t=T[f]; d=d.merge(t[['SEQN']+[c for c in t if c!='SEQN' and c not in d]],on='SEQN',how='left')
    o=pd.DataFrame({'w':d.WTMECPRP,'wdiet':d.WTDRD1PP,'st':d.SDMVSTRA,'psu':d.SDMVPSU,'exam':(d.RIDSTATR==2)&(d.WTMECPRP>0),'age':d.RIDAGEYR,'male':(d.RIAGENDR==1)*1.,'race':d.RIDRETH3})
    o['edu']=d.DMDEDUC2.map({1:0,2:0,3:1,4:2,5:3}); r=d.INDFMPIR
    o['pir']=np.select([r.isna(),r<1.3,r<3.5],[3,0,1],2)
    o['smk']=np.where(d.SMQ020==2,0,np.where((d.SMQ020==1)&(d.SMQ040==3),1,np.where((d.SMQ020==1)&d.SMQ040.isin([1,2]),2,np.nan)))
    o['novis']=np.where(d.OHQ030.isin([1,2]),0,np.where(d.OHQ030.between(3,7),1,np.nan))
    ctc=pd.concat([d[f'OHX{t}CTC'].map(lambda v: v.decode() if isinstance(v,bytes) else v) for t in TEETH],axis=1)
    o['dent']=d.OHDDESTS==1; o['dt']=(ctc=='Z').sum(axis=1); o['yj']=(ctc.isin(['Z','J']).any(axis=1))*1.
    o['ny']=(ctc=='Y').sum(axis=1); o['ymax']=((ctc=='Z')|(ctc=='Y')).any(axis=1)*1.   # Y = condition cannot be assessed
    o['nt']=pd.concat([d[f'OHX{t}TC'].isin([2,5]) for t in TEETH],axis=1).sum(axis=1); o['y']=(o.dt>0)*1.
    a,b,g,h=[hrs(d[c]) for c in ['SLQ300','SLQ310','SLQ320','SLQ330']]; ok=d.SLD012.notna()&d.SLD013.notna()
    d1,d2=(b-a)%24,(h-g)%24
    o['sg']=wrap((g+d2/2)-(a+d1/2)).where(ok); o['sj']=o.sg.abs(); o['on']=wrap(g-a).abs(); o['wk']=wrap(h-b).abs(); o['dur']=(5*d1+2*d2)/7
    o['shift']=np.where(d.OCQ670.isin([7,9]),np.nan,d.OCQ670.isin([2,5])*1.);   # refused/don't know = missing
    k=d.DR1DRSTZ==1; o['sug']=(d.DR1TSUGR/50).where(k); o['kc']=(d.DR1TKCAL/1000).where(k)
    return o
def fit(E,sub,X,y,fam):
    """Weighted GLM with Taylor-linearised, stratified, clustered variance (domain estimation)."""
    X=np.asarray(X,float); y=np.asarray(y,float); w=(sub.w/sub.w.mean()).to_numpy(); b=np.zeros(X.shape[1]); m0=np.average(y,weights=w)
    b[0]={'poi':np.log(m0) if m0>0 else 0,'log':np.log(m0/(1-m0)) if 0<m0<1 else 0,'lin':m0}[fam]
    for _ in range(60):
        e=X@b; mu={'poi':np.exp,'log':lambda e:1/(1+np.exp(-e)),'lin':lambda e:e}[fam](e); v={'poi':mu,'log':mu*(1-mu),'lin':np.ones_like(mu)}[fam]
        A=np.linalg.inv((X*(w*v)[:,None]).T@X); s=A@(X.T@(w*(y-mu))); b=b+s
        if abs(s).max()<1e-10: break
    U=pd.DataFrame(X*(w*(y-mu))[:,None]); U['st']=sub.st.to_numpy(); U['psu']=sub.psu.to_numpy(); U=U.groupby(['st','psu']).sum()
    U=U.reindex(pd.MultiIndex.from_frame(E[['st','psu']].drop_duplicates()),fill_value=0.); G=0
    for _,z in U.groupby(level=0):
        z=z.to_numpy(); c=z-z.mean(0); G=G+len(z)/(len(z)-1)*c.T@c
    V=A@G@A; return b,np.sqrt(np.diag(V)),V
def design(s,level):
    I=lambda v,ls:[(s[v]==l)*1. for l in ls]; c=[]
    if level>=1: c+=[(s.age-30)/10,s.male]+I('race',[1,2,4,6,7])
    if level>=2: c+=I('edu',[0,1,2])+I('pir',[0,1,3] if (s.pir==3).any() else [0,1])
    if level>=3: c+=I('smk',[1,2])+[s.novis,s.dur-7.5]
    return c
def analyse(T):
    P=derive(T); E=P[P.exam]; q=E[['st','psu']].drop_duplicates(); df=len(q)-q.st.nunique(); tc=stats.t.ppf(.975,df)
    A=E[E.age.between(20,39)&E.dent&(E.nt>0)&E.sj.notna()&E.edu.notna()&E.smk.notna()&E.novis.notna()]; rows=[]
    def add(name,s,level,y='y',fam='poi',x='sj',extra=()):
        one=[np.ones(len(s))]; C=design(s,level)+[s[e] for e in extra]
        b,se,V=fit(E,s,np.column_stack(one+[s[x]]+C),s[y],fam); L=[('per hour',b[1],se[1])]
        if x=='sj':
            b,se,V=fit(E,s,np.column_stack(one+[((s.sj>=1)&(s.sj<2))*1.,(s.sj>=2)*1.]+C),s[y],fam); L+=[('1-<2 h vs <1 h',b[1],se[1]),('>=2 h vs <1 h',b[2],se[2])]
        for t,bb,ss in L: rows.append(dict(model=name,n=len(s),contrast=t,b=bb,se=ss,ratio=np.exp(bb),lo=np.exp(bb-tc*ss),hi=np.exp(bb+tc*ss),p=2*stats.t.sf(abs(bb/ss),df)))
    for l in range(4): add(f'pr{l}',A,l)
    D=A[A.sug.notna()&(A.wdiet>0)]; D=D.assign(w=D.wdiet)   # day 1 dietary weight (WTDRD1PP), as CDC recommends
    add('or',A,3,fam='log'); add('count',A,3,y='dt'); add('root',A,3,y='yj'); add('noshift',A[A['shift']==0],3); add('le6',A[A.sj<=6],3); add('age34',A[A.age<=34],3)
    add('pirobs',A[A.pir<3],3); add('diet0',D,3); add('diet',D,3,extra=('sug','kc')); add('onset',A,3,x='on'); add('wake',A,3,x='wk')
    add('noY',A[A.ny==0],3); add('noYneg',A[~((A.ny>0)&(A.dt==0))],3); add('Ymax',A,3,y='ymax')
    return A,df,pd.DataFrame(rows)
if __name__=='__main__':
    T={f:pd.read_sas(os.path.join(sys.argv[1],f+'.xpt'),format='xport') for f in FILES}
    for t in T.values():
        num=t.select_dtypes('number').columns; t[num]=t[num].mask(t[num].abs()<1e-70,0)
    A,df,res=analyse(T); print('Analytic n =',len(A),' design df =',df,' unweighted cases =',int(A.y.sum())); print(res.round(4).to_string(index=False)); res.to_csv('nhanes_results.csv',index=False)

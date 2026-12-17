"""Educational, entirely synthetic oncology-style trial. Not a protocol or clinical recommendation."""
from pathlib import Path
import argparse
import math
import numpy as np
import pandas as pd
from scipy.stats import norm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ALPHA=.05
TARGET_POWER=.80
DESIGN_HR=.70
CONTROL_MEDIAN=12.0 # arbitrary months
ACCRUAL=18.0
FOLLOWUP=12.0
DROPOUT=-math.log(.95)/12 # arbitrary constant rate (5% by month 12)
HR_GRID=[1.0,.85,.75,.70,.65]

def event_target(hr=DESIGN_HR, alpha=ALPHA, power=TARGET_POWER, allocation=.5):
    if not 0<hr<1 or not 0<allocation<1: raise ValueError("design HR must be between 0 and 1")
    return math.ceil((norm.ppf(1-alpha/2)+norm.ppf(power))**2/(allocation*(1-allocation)*math.log(hr)**2))

def event_probability(rate, accrual=ACCRUAL, followup=FOLLOWUP, dropout=DROPOUT):
    k=rate+dropout
    # Integrate event-before-censor probability over uniform enrollment.
    return rate/k*(1-(math.exp(-k*followup)-math.exp(-k*(followup+accrual)))/(accrual*k))

def design():
    rate=math.log(2)/CONTROL_MEDIAN
    p0,p1=event_probability(rate),event_probability(rate*DESIGN_HR)
    d=event_target()
    n=2*math.ceil(d/(p0+p1)) # equal allocation, round up to even
    return dict(alpha=ALPHA,target_power=TARGET_POWER,design_hr=DESIGN_HR,
                control_median_months=CONTROL_MEDIAN,accrual_months=ACCRUAL,
                followup_months=FOLLOWUP,dropout_probability_12m=.05,
                required_events=d,event_probability_control=p0,event_probability_treatment=p1,
                total_n=n,expected_events=n*(p0+p1)/2)

def simulate(n,hr,rng):
    if n<4 or n%2: raise ValueError("n must be even and >=4")
    arm=np.repeat([0,1],n//2); rng.shuffle(arm)
    entry=rng.uniform(0,ACCRUAL,n)
    t=rng.exponential(1/(math.log(2)/CONTROL_MEDIAN*hr**arm))
    drop=rng.exponential(1/DROPOUT,n)
    admin=ACCRUAL+FOLLOWUP-entry
    time=np.minimum.reduce([t,drop,admin])
    event=(t<=drop)&(t<=admin)
    return pd.DataFrame(dict(id=np.arange(1,n+1),arm=arm,entry_month=entry,time_month=time,event=event.astype(int)))

def analyze(d):
    """Binary-arm Cox partial likelihood, continuous time (no ties); log-rank = score at beta=0."""
    time=d.time_month.to_numpy(); arm=d.arm.to_numpy(); event=d.event.to_numpy().astype(bool)
    if len(np.unique(time))!=len(time): raise ValueError("tied times not supported in this reference implementation")
    order=np.argsort(-time)
    x=arm[order]; e=event[order]
    a=np.cumsum(x)[e]; b=np.cumsum(1-x)[e]; ex=x[e]
    if not len(ex): raise ValueError("no events")
    def score(beta):
        r=np.exp(beta)
        p=a*r/(b+a*r)
        return np.sum(ex-p),np.sum(p*(1-p))
    u0,i0=score(0)
    if i0<=0: raise ValueError("no information")
    pval=2*norm.sf(abs(u0/np.sqrt(i0)))
    beta=0.
    for _ in range(50):
        u,i=score(beta)
        if i<=1e-12: raise ValueError("partial likelihood has insufficient information")
        step=np.clip(u/i,-2,2)
        beta+=step
        if abs(step)<1e-9: break
    else: raise ValueError("Cox fit did not converge")
    _,i=score(beta); se=1/np.sqrt(i)
    return dict(events=int(event.sum()),logrank_p=pval,log_hr=beta,hr=np.exp(beta),
                ci_lower=np.exp(beta-1.96*se),ci_upper=np.exp(beta+1.96*se))

def km(d):
    time=d.time_month.to_numpy(); event=d.event.to_numpy()
    z=pd.DataFrame({"time":time,"event":event}).groupby("time").event.agg(["sum","size"])
    risk=len(d)-z["size"].cumsum()+z["size"]
    return np.r_[0,z.index.to_numpy()],np.r_[1,np.cumprod(1-z["sum"]/risk)]

def run(reps=2000,seed=2027,root=Path(".")):
    out=root/"results"; out.mkdir(parents=True,exist_ok=True)
    data=root/"data"; data.mkdir(parents=True,exist_ok=True)
    study=design()
    pd.DataFrame([study]).to_csv(out/"design.csv",index=False)
    rng=np.random.default_rng(seed)
    rows=[]
    for hr in HR_GRID:
        res=pd.DataFrame([analyze(simulate(study["total_n"],hr,rng)) for _ in range(reps)])
        reject=np.mean(res.logrank_p<ALPHA)
        coverage=np.mean((res.ci_lower<=hr)&(hr<=res.ci_upper))
        se=math.sqrt(reject*(1-reject)/reps)
        rows.append(dict(true_hr=hr,replicates=reps,n=study["total_n"],
                         mean_events=res.events.mean(),rejection_rate=reject,mc_se=se,
                         ci_lower=max(0,reject-1.96*se),ci_upper=min(1,reject+1.96*se),
                         mean_log_hr=res.log_hr.mean(),log_hr_bias=res.log_hr.mean()-math.log(hr),
                         wald_ci_coverage=coverage))
    s=pd.DataFrame(rows); s.to_csv(out/"simulation_summary.csv",index=False)
    # Example dataset independent of the simulation stream. Entirely synthetic.
    ex=simulate(study["total_n"],DESIGN_HR,np.random.default_rng(seed+1))
    ex.to_csv(data/"synthetic_trial.csv",index=False,float_format="%.12g")
    ar=analyze(ex); pd.DataFrame([ar]).to_csv(out/"example_analysis.csv",index=False)
    fig,ax=plt.subplots(figsize=(7,4.5),layout="constrained")
    q=s.sort_values("true_hr"); ax.errorbar(q.true_hr,q.rejection_rate,yerr=[q.rejection_rate-q.ci_lower,q.ci_upper-q.rejection_rate],marker="o",capsize=4,color="#2563a6")
    ax.axhline(TARGET_POWER,color="#13795b",ls="--",label="Target power")
    ax.axhline(ALPHA,color="#a34d2c",ls=":",label="Nominal alpha")
    ax.axvline(DESIGN_HR,color="#999",lw=1)
    ax.set(xlabel="True treatment/control hazard ratio",ylabel="Empirical rejection proportion",ylim=(0,1.02),title="Synthetic randomized trial: power and type I error")
    ax.grid(alpha=.2);ax.legend(frameon=False);fig.savefig(out/"power.svg");plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,4.5),layout="constrained")
    for arm,color,label in [(0,"#355e8a","Control"),(1,"#167b65","Treatment")]:
        t,surv=km(ex[ex.arm==arm]); ax.step(t,surv,where="post",color=color,label=label)
    ax.set(xlabel="Months since randomization",ylabel="Synthetic progression-free probability",ylim=(0,1.02),title="Example synthetic trial: Kaplan–Meier curves")
    ax.grid(alpha=.2);ax.legend(frameon=False);fig.savefig(out/"example_km.svg");plt.close(fig)
    print(pd.DataFrame([study]).to_string(index=False)); print(s.to_string(index=False)); print(ar)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--reps",type=int,default=2000);p.add_argument("--seed",type=int,default=2027);p.add_argument("--root",type=Path,default=Path("."))
    args=p.parse_args();run(args.reps,args.seed,args.root)

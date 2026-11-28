"""Weighted empirical rarity scores, uncertainty bounds, and cluster inference."""
import numpy as np

def entry_weights(entries,mask):
    entries=np.asarray(entries);mask=np.asarray(mask,bool);counts=np.bincount(entries[mask],minlength=int(entries.max())+1)
    w=np.zeros(len(entries));w[mask]=1./counts[entries[mask]];return w

def empirical_p(calibration,weights,queries):
    x=np.asarray(calibration,float);w=np.asarray(weights,float);q=np.asarray(queries,float);total=w.sum()
    if total<=0:return np.full(q.shape,np.nan),np.full(q.shape,np.nan)
    valid=~np.isnan(x);order=np.argsort(x[valid]);sx=x[valid][order];sw=w[valid][order];cum=np.r_[0.,np.cumsum(sw)];unknown=w[~valid].sum()
    count=cum[np.searchsorted(sx,q,side='right')];lo=(1+count)/(1+total);hi=(1+count+unknown)/(1+total)
    lo[np.isposinf(q)]=1.;hi[np.isposinf(q)]=1.;lo[np.isnan(q)]=0.;hi[np.isnan(q)]=1.
    return np.clip(lo,0,1),np.clip(hi,0,1)

def leave_entry_out_p_all(scores,entries,mask):
    """Vectorized complete-entry exclusion for every reference-chain query."""
    x=np.asarray(scores,float);entries=np.asarray(entries);w=entry_weights(entries,mask);total=w.sum();lo,hi=empirical_p(x,w,x)
    order=np.lexsort((x,entries));ee=entries[order];xx=x[order];known_w=w[order]*(~np.isnan(xx))
    starts=np.r_[0,1+np.flatnonzero(np.diff(ee))];ends=np.r_[starts[1:],len(x)];cs=np.cumsum(known_w)
    local=cs-np.repeat(np.r_[0.,cs[starts[1:]-1]],ends-starts)
    tie_end=np.r_[np.flatnonzero((ee[1:]!=ee[:-1])|(xx[1:]!=xx[:-1])),len(x)-1]
    local_right=np.repeat(local[tie_end],np.diff(np.r_[-1,tie_end]));contribution=np.empty(len(x));contribution[order]=local_right
    ew=np.bincount(entries,weights=w);uw=np.bincount(entries,weights=w*np.isnan(x));remaining=total-ew[entries];den=remaining+1
    lo=(lo*(total+1)-contribution)/den;hi=(hi*(total+1)-contribution-uw[entries])/den
    lo[remaining<=1e-12]=np.nan;hi[remaining<=1e-12]=np.nan
    lo=np.clip(lo,0,1);hi=np.maximum(lo,np.clip(hi,0,1));lo[np.isposinf(x)]=1;hi[np.isposinf(x)]=1;lo[np.isnan(x)]=0;hi[np.isnan(x)]=1
    return lo,hi

def weighted_auc(hp,hp_weights,nhp,nhp_weights):
    p=np.asarray(hp,float);pw=np.asarray(hp_weights,float);n=np.asarray(nhp,float);nw=np.asarray(nhp_weights,float)
    if len(p)==0 or len(n)==0 or pw.sum()<=0 or nw.sum()<=0:return float('nan')
    assert not np.isnan(p).any() and not np.isnan(n).any()
    order=np.argsort(n);n=n[order];nw=nw[order];cum=np.r_[0.,np.cumsum(nw)]
    left=cum[np.searchsorted(n,p,'left')];right=cum[np.searchsorted(n,p,'right')]
    values=(nw.sum()-right+.5*(right-left))/nw.sum();return float(np.dot(pw,values)/pw.sum())

def auc_bounds(hp,hpw,nhp,nhpw):
    hp=np.asarray(hp,float);nhp=np.asarray(nhp,float)
    lower=weighted_auc(np.where(np.isnan(hp),np.inf,hp),hpw,np.where(np.isnan(nhp),0.,nhp),nhpw)
    upper=weighted_auc(np.where(np.isnan(hp),0.,hp),hpw,np.where(np.isnan(nhp),np.inf,nhp),nhpw)
    return lower,upper

def cluster_bootstrap_bounds(lower,upper,replicates=5000,seed=1):
    lo=np.asarray(lower,float);hi=np.asarray(upper,float);assert lo.shape==hi.shape and np.all(lo<=hi+1e-12)
    if len(lo)==0:return [float('nan'),float('nan')]
    values,counts=np.unique(np.column_stack([lo,hi]),axis=0,return_counts=True);rng=np.random.default_rng(seed)
    draws=rng.multinomial(len(lo),counts/counts.sum(),size=replicates);est=draws@values/len(lo)
    return [float(np.quantile(est[:,0],.025)),float(np.quantile(est[:,1],.975))]

def entry_event_envelope(lower,upper,confidence=.95):
    """Conservative binomial envelope: mean fraction lies between P(all),P(any).

    This needs independent/exchangeable entry (or sequence-cluster) units, never
    assumes independent chains inside a unit, and does not collapse at 0 or 1.
    """
    from scipy.stats import beta
    lo=np.asarray(lower);hi=np.asarray(upper);n=len(lo);alpha=1-confidence
    if not n:return [float('nan'),float('nan')]
    all_yes=int(np.sum(lo>=1-1e-12));any_yes=int(np.sum(hi>1e-12))
    lower_bound=0. if all_yes==0 else float(beta.ppf(alpha/2,all_yes,n-all_yes+1))
    upper_bound=1. if any_yes==n else float(beta.ppf(1-alpha/2,any_yes+1,n-any_yes))
    return [lower_bound,upper_bound]

class ReferenceCDF:
    def __init__(self,scores,entries,mask,balanced=True):
        self.scores=np.asarray(scores,float);self.entries=np.asarray(entries);self.mask=np.asarray(mask,bool)
        self.weights=entry_weights(entries,mask) if balanced else np.asarray(mask,float)
        self.total=float(self.weights.sum());valid=~np.isnan(self.scores)
        order=np.argsort(self.scores[valid]);self.sorted=self.scores[valid][order];self.cum=np.r_[0.,np.cumsum(self.weights[valid][order])]
        self.unknown=float(self.weights[~valid].sum())
        ix=np.flatnonzero(self.mask);order=np.argsort(self.entries[ix],kind='stable');ix=ix[order]
        splits=np.r_[0,1+np.flatnonzero(np.diff(self.entries[ix])),len(ix)]
        self.entry_indices={self.entries[ix[a]]:ix[a:b] for a,b in zip(splits[:-1],splits[1:]) if b>a}
    def p(self,score,exclude_entry=None):
        if np.isnan(score):return 0.,1.
        if np.isposinf(score):return 1.,1.
        count=float(self.cum[np.searchsorted(self.sorted,score,'right')]);unknown=self.unknown;total=self.total
        if exclude_entry in self.entry_indices:
            ix=self.entry_indices[exclude_entry];w=self.weights[ix];x=self.scores[ix]
            count-=float(w[(~np.isnan(x))&(x<=score)].sum());unknown-=float(w[np.isnan(x)].sum());total-=float(w.sum())
        if total<=0:return float('nan'),float('nan')
        return max(0.,min(1.,(1+count)/(1+total))),max(0.,min(1.,(1+count+unknown)/(1+total)))
    def auc(self,score,exclude_entry=None):
        """Probability a positive outranks a null, half credit for ties."""
        assert not np.isnan(score) and self.unknown<1e-9
        left=float(self.cum[np.searchsorted(self.sorted,score,'left')]);right=float(self.cum[np.searchsorted(self.sorted,score,'right')]);total=self.total
        if exclude_entry in self.entry_indices:
            ix=self.entry_indices[exclude_entry];w=self.weights[ix];x=self.scores[ix]
            left-=float(w[x<score].sum());right-=float(w[x<=score].sum());total-=float(w.sum())
        return float((total-right+.5*(right-left))/total) if total>0 else float('nan')

def paired_test(differences,seed=812):
    """Exact sign enumeration of Wilcoxon ranks, including tied absolute ranks."""
    from scipy.stats import rankdata
    d=np.asarray(differences,float);d=d[np.isfinite(d)];nz=d[np.abs(d)>1e-12]
    if len(nz):
        ranks=rankdata(np.abs(nz),method='average');obs=abs(np.dot(np.sign(nz),ranks));sums=np.array([0.])
        for r in ranks:sums=np.r_[sums+r,sums-r]
        p=float(np.mean(np.abs(sums)>=obs-1e-10))
    else:p=1.
    rng=np.random.default_rng(seed);means=rng.choice(d,size=(10000,len(d)),replace=True).mean(1) if len(d) else np.array([np.nan])
    return {'n_motifs':len(d),'nonzero_pairs':len(nz),'mean_difference':float(np.mean(d)) if len(d) else float('nan'),
        'motif_bootstrap_95CI':np.quantile(means,[.025,.975]).tolist(),'exact_signed_rank_p':p,'differences':d.tolist()}

def holm(values):
    p=np.asarray(values,float);order=np.argsort(p);adjusted=np.empty(len(p));running=0.
    for i,j in enumerate(order):running=max(running,(len(p)-i)*p[j]);adjusted[j]=min(1.,running)
    return adjusted.tolist()

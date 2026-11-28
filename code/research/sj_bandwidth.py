"""Sheather--Jones 1991 direct plug-in, independent binned implementation.

Formula/pilot constants checked against R stats bw.SJ(method='dpi').
This is DPI, not ISJ and not the solve-the-equation variant. Bin origin at the
sample minimum is translation invariant and differs slightly from R binning.
"""
import numpy as np
from scipy.signal import correlate


def sj_dpi(x,bins=1024):
    x=np.asarray(x,float);n=len(x)
    if n<3 or not np.all(np.isfinite(x)):raise ValueError('Need finite observations')
    scale=min(np.std(x,ddof=1),np.subtract(*np.percentile(x,[75,25]))/1.349)
    if scale<=0:raise ValueError('Degenerate dispersion')
    counts,edges=np.histogram(x,bins=bins,range=(float(x.min()),float(x.max())+np.ptp(x)*.01))
    lag=correlate(counts.astype(float),counts.astype(float),mode='full',method='fft')[bins-1:]
    lag[0]*=.5;weights=lag*2;weights[0]=lag[0]*2
    # All ordered pairs (including diagonal), divided by n(n-1), as in the
    # derivative functional pilot convention. Positive lags need multiplicity 2.
    weights[1:]=2*lag[1:];distance=np.arange(bins)*(edges[1]-edges[0])
    def functional(h,degree):
        z=distance/h;z2=z*z
        poly=z2*z2-6*z2+3 if degree==4 else z2**3-15*z2*z2+45*z2-15
        return np.dot(weights,np.exp(-z2/2)*poly)/(np.sqrt(2*np.pi)*n*(n-1)*h**(degree+1))
    curvature=-functional(1.23*scale*n**(-1/9),6)
    if curvature<=0:raise ValueError('Nonpositive sixth derivative pilot')
    pilot=(2.394/(n*curvature))**(1/7);roughness=functional(pilot,4)
    if roughness<=0:raise ValueError('Nonpositive density roughness')
    return float((1/(2*np.sqrt(np.pi)*n*roughness))**.2)

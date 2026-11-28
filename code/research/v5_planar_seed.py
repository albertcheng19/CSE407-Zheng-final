"""Exact planar Procrustes residuals for three-point seeds; SVD for degeneracy."""
import numpy as np
from numba import njit
from fast_ma import fit

@njit(cache=True)
def triangle_coordinates(x):
    a=x[1]-x[0];b=x[2]-x[0];d=np.sqrt(np.sum(a*a));area=np.sqrt(np.sum(np.cross(a,b)**2))
    if d<1e-10 or area<1e-10*d*np.sqrt(np.sum(b*b)):return np.zeros((3,2)),False
    u=np.sum(a*b)/d;v=area/d
    p=np.empty((3,2));p[0,0]=-(d+u)/3;p[1,0]=(2*d-u)/3;p[2,0]=(2*u-d)/3
    p[0,1]=-v/3;p[1,1]=-v/3;p[2,1]=2*v/3
    return p,True

@njit(cache=True)
def seed_fit_precomputed(p,okp,x,y):
    q,okq=triangle_coordinates(y)
    if not okp or not okq:
        _,_,r,e=fit(x,y);return r,e
    trace=0.;skew=0.
    for i in range(3):trace+=p[i,0]*q[i,0]+p[i,1]*q[i,1];skew+=p[i,0]*q[i,1]-p[i,1]*q[i,0]
    den=np.sqrt(trace*trace+skew*skew)
    if den<1e-20:
        _,_,r,e=fit(x,y);return r,e
    c=trace/den;s=skew/den;errors=np.empty(3)
    for i in range(3):
        dx=c*p[i,0]-s*p[i,1]-q[i,0];dy=s*p[i,0]+c*p[i,1]-q[i,1];errors[i]=np.sqrt(dx*dx+dy*dy)
    return np.sqrt(np.sum(errors*errors)/3),errors

@njit(cache=True)
def seed_fit(x,y):
    p,okp=triangle_coordinates(x)
    return seed_fit_precomputed(p,okp,x,y)

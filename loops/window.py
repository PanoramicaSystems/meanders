"""Diagnostic independent of analytic_checks.py. Requires NumPy; no rigorous FFT rounding enclosure."""
import numpy as np
from math import pi, log, sqrt, exp
a=1/pi-1/4
b=1/(4*pi)
c=b/4
tc=1/(2*b-a)
qc=tc+1
Hc=1+tc*a
L=c*tc/Hc
K=qc**2/(2*c*tc**3*Hc)
# For the weighted sum of 2n+1 iid integer summands, we need mass n+1.
# Retain terms through n+1 only. Damping radius r=exp(-6/n) bounds
# the unwanted positive aliases from period 8n by exp(-48) after rescaling.
# All computations following this analytic alias bound use floating point.
print("order, ratios to critical-window equivalent for h = -0.5, 0, +0.5")
for n in (32,128,512,2048,8192,32768,131072,524288):
    j=np.arange(2,n+2,dtype=float)
    p=np.empty(n+2)
    p[0]=0
    p[1]=1/16
    p[2:]=np.cumprod(((2*j-3)/(2*j))**2)*p[1]
    T=np.fft.rfft(p*np.exp((-6/n)*np.arange(n+2)),n=8*n)
    result=[]
    for h in (-.5,0,.5):
        q=qc*exp(h*sqrt(log(n)/n))
        t=q-1
        H=1+t*a
        f=(1+t*T)/H
        mass=np.fft.irfft(f**(2*n+1),n=8*n)[n+1]*exp(6*(n+1)/n)
        value=mass*H/((2*n+1)*t*p[-1])
        prediction=Hc/(2*tc*c*sqrt(2*pi*L))*n**1.5/sqrt(log(n))*exp(-K*h*h)
        result.append(value/prediction)
    print(n,*[f'{x:.6f}' for x in result],flush=True)

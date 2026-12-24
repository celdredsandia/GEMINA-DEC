"""Ohmic bracket with a non-diagonal star, 1D periodic, SMOOTH temperature: how fast does the spurious dependence of the
fields on T vanish (companion of metric_weights.py), and heat conduction: which weight gives Fourier's law."""
import numpy as np
def run(n,amp):
    xi=(np.arange(n)+.5)/n; v=np.arange(n)/n; I=np.eye(n); sh=lambda k:np.roll(I,k,axis=1)
    J=1+.5*np.sin(2*np.pi*xi)
    P0=(sh(0)+sh(1))/2; R=(26*sh(0)-sh(1)-sh(-1))/24*n; W=np.diag(1/J/n); M=R.T@W@R
    E=np.cos(2*np.pi*xi)/n; T=1+amp*np.sin(2*np.pi*(v+.1)); Tb=P0@T
    ref=M@E; out={}
    s=np.diag(Tb**-.5); D=np.diag(Tb)
    out['W1']=D@s@M@s@E; out['W2']=D@(np.diag(1/Tb)@M+M@np.diag(1/Tb))@E/2; out['W3']=D@R.T@W@np.diag(1/Tb)@R@E
    out['W4']=R.T@np.diag(Tb)@W@np.diag(1/Tb)@R@E
    return {k:np.linalg.norm(x-ref)/np.linalg.norm(ref) for k,x in out.items()}
if __name__=='__main__':
    for amp in (.1,.5,.9):
        for n in (16,32,64,128,256):
            print(amp,n,' '.join(f'{k} {e:.3e}' for k,e in run(n,amp).items()))

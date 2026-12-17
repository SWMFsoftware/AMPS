"""Periodic midpoint Maxwell test in coordinates translating at constant U."""
import json
import numpy as np
from scipy.linalg import solve

def periodic_case(n, dt, duration, speed, fault=False):
    h=2*np.pi/n
    x=h*np.arange(n)
    identity=np.eye(n)
    derivative=(np.roll(identity,1,axis=1)-np.roll(identity,-1,axis=1))/(2*h)
    # On fields varying in x only, (Ey,Bz) have stationary-frame
    # characteristics with velocities +c and -c. The coordinate speed
    # subtracts U from both velocities. The real-space midpoint
    # implementation is independent of the Fourier phase oracle.
    action=np.block([[speed*derivative,-derivative],[-derivative,speed*derivative]])
    matrix=np.eye(2*n)-dt/2*action
    advance=solve(matrix,np.eye(2*n)+dt/2*action)
    wave=np.cos(2*x)+.1*np.sin(5*x)
    z=np.r_[wave,.25*wave]
    z0=z.copy()
    energy=z@z
    worst_energy=0.
    # A manufactured translated wind charge is still in the moving
    # frame. A second charge harmonic is held at fixed laboratory
    # coordinates and thus crosses the moving grid with velocity -U.
    # The integrated path current is computed from the analytic integral
    # of rho times relative velocity, not from the discrete endpoint RHS.
    modes=np.array([2,3])
    phase=modes[:,None]*x
    amplitudes=np.array([.07,.13])
    velocity=np.array([0.,-speed])
    modified=np.sin(modes*h)/h
    density=lambda t: np.sum(amplitudes[:,None]*np.cos(phase-modes[:,None]*velocity[:,None]*t),axis=0)
    # The modified wave number relates cell charge to the independent
    # current discretization. k/k_h is the integrated shape correction
    # needed to place the prescribed Fourier current on the centred stencil.
    e=np.sum((4*np.pi*amplitudes/modified)[:,None]*np.sin(phase),axis=0)
    e_initial=e.copy()
    worst_continuity=worst_gauss=0.
    steps=round(duration/dt)
    for step in range(steps):
        start=step*dt
        end=start+dt
        integral=np.sum((amplitudes/modified)[:,None]*(
            np.sin(phase-modes[:,None]*velocity[:,None]*start)-
            np.sin(phase-modes[:,None]*velocity[:,None]*end)),axis=0)
        if fault:
            integral*=0.
        worst_continuity=max(worst_continuity,np.max(abs(density(end)-density(start)+derivative@integral)))
        e-=4*np.pi*integral
        worst_gauss=max(worst_gauss,np.max(abs(derivative@e-4*np.pi*density(end))))
        z=advance@z
        worst_energy=max(worst_energy,abs(z@z/energy-1))
    k=np.rint(np.fft.fftfreq(n)*n)
    kh=np.sin(k*h)/h
    y0,b0=np.split(z0,2)
    forward=np.fft.ifft(np.fft.fft(y0+b0)*np.exp(2j*steps*np.arctan((speed-1)*kh*dt/2))).real
    backward=np.fft.ifft(np.fft.fft(y0-b0)*np.exp(2j*steps*np.arctan((speed+1)*kh*dt/2))).real
    oracle=np.r_[(forward+backward)/2,(forward-backward)/2]
    exact=np.r_[
        (.625*(np.cos(2*(x+(speed-1)*duration))+.1*np.sin(5*(x+(speed-1)*duration)))+
         .375*(np.cos(2*(x+(speed+1)*duration))+.1*np.sin(5*(x+(speed+1)*duration)))),
        (.625*(np.cos(2*(x+(speed-1)*duration))+.1*np.sin(5*(x+(speed-1)*duration)))-
         .375*(np.cos(2*(x+(speed+1)*duration))+.1*np.sin(5*(x+(speed+1)*duration)))) ]
    return dict(n=n,dt=dt,U=speed,fault=fault,continuity=float(worst_continuity),
        gauss=float(worst_gauss),vacuum_energy=float(worst_energy),phase_oracle=float(np.max(abs(oracle-z))),
        continuum_error=float(np.linalg.norm(exact-z)/np.linalg.norm(exact)),retained_field_displacement=float(np.linalg.norm(e-e_initial)))

results=[periodic_case(n,.125*32/n,8.,.37) for n in (64,128,256)]
results+=[periodic_case(32,.125,8.,0.),periodic_case(32,.125,8.,.37,True)]
passed=all(max(r['continuity'],r['gauss'],r['vacuum_energy'],r['phase_oracle'])<3e-12 for r in results[:-1])
passed &= results[-1]['gauss']>0.1 and all(
    results[i]['continuum_error']/results[i+1]['continuum_error']>3.3 for i in range(2))
print(json.dumps(dict(status='PASS' if passed else 'FAIL',cases=results),indent=2))
raise SystemExit(0 if passed else 1)

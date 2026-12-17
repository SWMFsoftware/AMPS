"""Resolve the return from a pinned wall in a cold-plasma 1-D packet test.

Use a staggered spatial discretization of E_t=-dB/dx-j, B_t=-dE/dx
and j_t=omega_p^2 E. The current variable includes the 4*pi factor.
The discrete analytic traveling spectrum sets all three time levels.
Compare the bounded steps with the incident trace and its odd image.
"""

import json
import numpy as np


def test(width, plasma_frequency):
    h, dt = .125, .05
    n = round(width/h)
    # An odd electric extension over a period of two box widths
    # implements both pinned walls already at the initial time.
    k = 2*np.pi*np.fft.fftfreq(2*n,h)
    derivative = 2*np.sin(k*h/2)/h
    omega = np.sign(k)*np.sqrt(derivative**2+plasma_frequency**2)
    carrier = 1.45
    positive = (k > 0.) & (abs(k-carrier) < .95)
    k = k[positive]
    derivative = derivative[positive]
    omega = omega[positive]
    theta = 2*np.arcsin(dt*omega/2)
    spectrum = np.exp(-.5*(3.5*(k-carrier))**2)*np.exp(-38j*k)
    spectrum /= spectrum.real.size/12

    def initial(x, multiplier):
        return np.real(np.exp(1j*x[:,None]*k) @ (spectrum*multiplier))

    x = h*np.arange(n+1)
    face_x = x[:-1]+h/2
    shifted_b = derivative/omega*np.exp(.5j*theta)
    shifted_j = 1j*plasma_frequency**2/omega*np.exp(.5j*theta)
    e = initial(x,1.)-initial(-x,1.)
    b = initial(face_x,shifted_b)+initial(-face_x,shifted_b)
    j = initial(x,shifted_j)-initial(-x,shifted_j)
    e[[0,-1]] = j[[0,-1]] = 0.
    probe = 52.
    probe_index = round(probe/h)
    times = np.arange(round(65./dt))*dt
    measured = []
    for _ in times:
        measured.append(e[probe_index])
        b -= dt*np.diff(e)/h
        j += dt*plasma_frequency**2*e
        e[1:-1] -= dt*(np.diff(b)/h+j[1:-1])

    def wave_trace(position):
        return np.real(np.exp(-1j*times[:,None]*theta/dt) @
                       (spectrum*np.exp(1j*k*position)))

    incident = wave_trace(probe)
    # E has an odd image at the pinned wall. The independent Fourier
    # prediction already includes the impedance and all grid dispersion.
    returned = -wave_trace(2*width-probe)
    amplitude = np.linalg.norm(incident)
    observed = np.asarray(measured)-incident
    fraction = float(np.linalg.norm(observed)/amplitude)
    error = float(np.linalg.norm(observed-returned)/amplitude)
    gate = .01
    accurate = error < 2e-5
    return dict(width=width, omega_p=plasma_frequency, sample_h=h, dt=dt,
                reflected_amplitude=fraction, image_error=error, prediction="PASS" if accurate else "FAIL",
                window_status="FAIL" if fraction > gate else "PASS",
                scope="1-D pinned-wall surrogate over the declared time window")


if __name__ == "__main__":
    result = [test(width,frequency) for frequency in (0., .4) for width in (64.,128.)]
    print(json.dumps(result,indent=2,allow_nan=False))
    raise SystemExit(any(row["prediction"]!="PASS" or (row["width"]==64.) !=
                         (row["window_status"]=="FAIL") for row in result))

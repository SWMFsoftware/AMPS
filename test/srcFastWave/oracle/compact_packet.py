"""Independent transverse-invariant reference and observer for the compact slab.

Per unit transverse area the linear response is exactly one dimensional:
parallel-to-x basis integrals represent E_x and B_z, while the transverse
electric field uses the scalar nodal basis and its x derivative drives B_z.
The nodal method instead lumps the E metric and uses cell-centred B_z.
Particle velocities are retained at both Gauss sites in each x cell.
"""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from scipy.optimize import brentq
from scipy.interpolate import PchipInterpolator
from scipy.signal.windows import tukey
from types import SimpleNamespace
from math import comb

from fw_bloch import EdgeFace, generator, lattice, physical_mode, edge_value, face_value, SPECIES, N0, B0
from score_analytic_wave import continuum


# Default compact-slab launch centre and probe planes (solver length units).
# compact-interface moves the centre onto the coarse-to-fine face x=64 and
# reads x=63, 65 and 68 (see FastWaveAnalytic::ParseAMR).
DEFAULT_CENTRE = -32.
DEFAULT_PROBES = (32., 96., 192.)
INTERFACE_CENTRE = 64.
INTERFACE_PROBES = (63., 65., 68.)


def modes(vacuum, amplitude, centre=DEFAULT_CENTRE):
    for m in range(4, 13):
        k = 2*np.pi*m/256
        b = 2*amplitude*comb(8,m-4)/256*np.exp(1j*k*(-centre))
        if vacuum:
            yield k, k, b, b*np.array([0, 1, 0]), np.zeros((2,3))
        else:
            _, w, e, magnetic, v = continuum(k)
            yield k, w, b, b*e/magnetic[2], b*np.array(v)/magnetic[2]


def bases(order, points):
    t = np.asarray(points)
    if order == 1:
        return np.array([1-t,t]).T, np.ones((t.size,1))
    return np.array([2*(t-.5)*(t-1),4*t*(1-t),2*t*(t-.5)]).T, np.array([3-4*t,4*t-1]).T


def history(method, mesh, vacuum, dt, steps, amplitude, fine_response_scale=1., coarse_spacing=None,
            *, whole_edge_trial=None, audit=None, centre=DEFAULT_CENTRE, probe_planes=DEFAULT_PROBES):
    """Assemble in physical coordinates and solve the linear midpoint step directly.

    centre and probe_planes select the launch and readout positions. The
    defaults are the compact-slab values; compact-interface passes
    INTERFACE_CENTRE and INTERFACE_PROBES.
    """
    if whole_edge_trial is not None and (method != 'whole-edge' or
            whole_edge_trial not in ('probe', 'metric', 'lift')):
        raise ValueError('unknown whole-edge reconstruction trial')
    coarse = .5 if mesh in ('fine','mixed-fine') else 1.
    if coarse_spacing is not None:
        coarse=coarse_spacing
    mixed = mesh in ('mixed','mixed-fine')
    left = np.arange(0.,256.,coarse)
    refined = mixed & (left>=64.) & (left<128.)
    x = np.sort(np.r_[left,left[refined]+coarse/2])
    h = np.diff(np.r_[x,256.])
    n = len(x)
    nodal = method in ('native','composite-nodal')
    degree = 2 if method=='edge-face' else 1
    size = n*degree
    cell = np.arange(n)
    node = (cell[:,None]*degree+np.arange(degree+1))%size
    interval = cell[:,None]*degree+np.arange(degree)
    sites, weights = np.polynomial.legendre.leggauss(2)
    sites, weights = (sites+1)/2, weights/2
    g, a = bases(degree,sites)
    sample_weight = (h[:,None]*weights).ravel()
    W = sparse.diags(sample_weight)
    site_rows = np.arange(n*len(sites)).reshape(n,-1)

    def interp(rows, cols, entries, shape):
        r,c,v=np.broadcast_arrays(rows,cols,entries)
        return sparse.csr_matrix((v.ravel(),(r.ravel(),c.ravel())),shape=shape)

    Hn = interp(site_rows[:,:,None],node[:,None,:],g[None,:,:],(2*n,size))
    Hi = interp(site_rows[:,:,None],interval[:,None,:],a[None,:,:]/h[:,None,None],(2*n,size))
    grad = interp(interval[:,:,None],np.stack([node[:,:-1],node[:,1:]],axis=2),
                  np.array([-1.,1.]),(size,size))
    if nodal:
        Hx = Hy = Hn
        hn=np.asarray(Hn.T @ sample_weight).ravel()
        mx = my = sparse.diags(hn)
        mb = sparse.diags(h)
        curl = sparse.diags(1/h) @ grad
        mid = x+h/2
    else:
        Hx,Hy = Hi,Hn
        mx = mb = Hi.T @ W @ Hi
        # Quadratic transverse E needs three quadrature points for its
        # exact metric. The PIC response still uses the two actual sites.
        metric_sites,metric_weights=np.polynomial.legendre.leggauss(3)
        values,_=bases(degree,(metric_sites+1)/2)
        local=h[:,None,None]*(values.T@(metric_weights[:,None]*values))/2
        my=interp(node[:,:,None],node[:,None,:],local,(size,size))
        curl=grad

    if whole_edge_trial is not None:
        from whole_edge_reconstruction import WholeEdgeLine
        reconstruction = WholeEdgeLine(h)
        if whole_edge_trial == 'metric':
            # A cheap vacuum-dispersion control. Half consistent and
            # half row-sum lumped transverse electric mass cancels the
            # leading uniform axial vacuum phase error. Keep the original
            # marker response so we can test whether this helps plasma.
            my = .5 * (my + sparse.diags(np.asarray(my.sum(axis=1)).ravel()))
        if whole_edge_trial == 'lift':
            # The global algebra still solves one E_x integral and one
            # E_y node per axial interval (per unit transverse length).
            # Fields gain a wider reconstruction, shared by their metric
            # and their particle gather. Its transpose in the current
            # gives exactly the particle work on the same electric field.
            Hy, Hx = reconstruction.maps(sites)
            points, weights4 = np.polynomial.legendre.leggauss(4)
            nodal_metric, integral_metric = reconstruction.maps((points + 1) / 2)
            # Four Gauss points integrate the product of two cubics
            # exactly. The physical PIC load still has two sites per cell.
            q = sparse.diags((h[:, None] * weights4 / 2).ravel())
            mx = mb = integral_metric.T @ q @ integral_metric
            my = nodal_metric.T @ q @ nodal_metric

    H=sparse.block_diag((Hx,Hy),format='csr')
    E=sparse.block_diag((mx,my),format='csr')
    C=sparse.hstack((sparse.csr_matrix((size,size)),curl),format='csr')
    dual=(C.T@mb).tocsr()
    X=(x[:,None]+h[:,None]*sites).ravel()
    nodes=(x[:,None]+h[:,None]*np.arange(degree)/degree).ravel()
    ends=(x[:,None]+h[:,None]*(np.arange(degree)+.5)/degree).ravel()
    widths=np.repeat(h/degree,degree)
    e=np.zeros(2*size)
    b=np.zeros(size)
    v=np.zeros((2,4*n))
    launched=list(modes(vacuum,amplitude,centre))
    for k,w,bk,ek,vk in launched:
        def wave(x, phasor):
            return np.real(np.exp(1j*k*x)*phasor)
        if nodal:
            e[:size]+=wave(nodes,ek[0])
            b+=wave(mid,bk)
        else:
            e[:size]+=widths*wave(ends,ek[0])*np.sinc(k*widths/(2*np.pi))
            # Curl of the analytic vector potential at the two endpoints
            # is the exact integral of B_z on an x interval of the slab.
            b+=widths*wave(ends,bk)*np.sinc(k*widths/(2*np.pi))
        e[size:]+=wave(nodes,ek[1])
        for s in range(2):
            for d in range(2):
                v[s,d*2*n:(d+1)*2*n]+=wave(X,vk[s,d])
    # Fine-leaf response perturbation is a reference-only negative
    # control. Apply it consistently to the source and implicit current
    # so that an energy check alone need not reveal the wrong density.
    response_weights=sample_weight*np.repeat(np.where(h<coarse,fine_response_scale,1.),2)
    W2=sparse.diags(np.tile(response_weights,2),format='csr')
    half=dt/2
    operator=E+half**2*dual@C
    rotators=[]
    if not vacuum:
        I=sparse.eye(2*n,format='csr')
        for q,m in SPECIES:
            t=half*q*B0/m
            rot=sparse.bmat([[I,t*I],[-t*I,I]],format='csr')/(1+t*t)
            rotators.append(rot)
            operator+=4*np.pi*N0*half**2*q*q/m*(H.T@W2@rot@H)
    lu=splu(operator.tocsc())

    probes=np.array(probe_planes,dtype=float)
    leaf=np.searchsorted(x,probes,side='right')-1
    N,I=bases(degree,(probes-x[leaf])/h[leaf])
    if nodal:
        # Every probe plane has equal-size cells on both sides (the
        # default planes and x=63, 65, 68 of compact-interface). Their
        # nodal reconstruction averages the centres either side.
        if np.any(probes != x[leaf]) or np.any(h[leaf] != h[(leaf-1)%n]):
            raise ValueError('nodal probe requires a node between equal cells')
        Bobs=lambda y: (y[(leaf-1)%n]+y[leaf])/2
        Ex=lambda y: np.sum(N*y[node[leaf]],axis=1)
    else:
        Bobs=lambda y: np.sum(I*y[interval[leaf]],axis=1)/h[leaf]
        Ex=Bobs
    if whole_edge_trial is not None:
        # All three probes are left faces. B_z and E_x are integrals
        # along x per unit transverse measure. E_y is already nodal.
        if np.any(probes != x[leaf]):
            raise ValueError('recovered probe requires left-face positions')
        _, sample_integral = reconstruction.maps([0.])
        probe_rows = sample_integral[leaf]
        Bobs = Ex = lambda y: probe_rows @ y
    result=np.zeros((steps+1,len(probes),6))
    residual=0.
    for j in range(steps+1):
        result[j,:,0]=Ex(e[:size])
        result[j,:,1]=np.sum(N*e[size:][node[leaf]],axis=1)
        result[j,:,5]=Bobs(b)
        if audit is not None:
            if method != 'whole-edge':
                raise ValueError('this cut and metric audit uses whole-edge flux units')
            # The field is the perturbation about B0. The common 1/(8pi)
            # factor cancels in relative energy; the kinetic term then
            # has coefficient 4pi n0 m. For this slab, sum of the B_z
            # integrals is its periodic through-flux per unit y-length.
            energy = e @ (E @ e) + b @ (mb @ b)
            for s, (_, mass) in enumerate(SPECIES):
                energy += 4*np.pi*N0*mass * (v[s] @ (W2 @ v[s]))
            flux = np.sum(b)
            if j == 0:
                initial_energy, initial_flux = energy, flux
                flux_scale = np.sum(np.abs(b))
                audit.update(max_energy_drift=0., max_cut_flux_drift=0.,
                             electric_dofs=operator.shape[0], matrix_nnz=operator.nnz)
            audit['max_energy_drift'] = max(audit['max_energy_drift'], abs(energy/initial_energy-1))
            audit['max_cut_flux_drift'] = max(audit['max_cut_flux_drift'], abs(flux-initial_flux)/flux_scale)
        if j==steps:
            break
        rhs=E@e+half*(dual@b)
        for s,((q,_),rot) in enumerate(zip(SPECIES,rotators)):
            rhs-=4*np.pi*N0*half*q*(H.T@W2@(rot@v[s]))
        median=lu.solve(rhs)
        residual=max(residual,np.linalg.norm(operator@median-rhs)/np.linalg.norm(rhs))
        sample=H@median
        for s,((q,m),rot) in enumerate(zip(SPECIES,rotators)):
            v[s]=2*(rot@(v[s]+half*q/m*sample))-v[s]
        b-=dt*(C@median)
        e=2*median-e
    return result,residual


def calibration(method, h, vacuum, dt):
    """Point-sampled B_z/E_y on the same planes and midpoint frequency band."""
    k=np.arange(2,17)*2*np.pi/256
    if vacuum:
        eigen_guess=k
    else:
        # The outer taper reaches beyond the launch band. Only use
        # roots inside the cold-branch bracket of the analytic fixture.
        k=k[1:-3]
        eigen_guess=[continuum(w)[1] for w in k]
    frequency,impedance=[],[]
    for wave,guess in zip(k,eigen_guess):
        nodal=method in ('native','composite-nodal')
        if method=='whole-edge':
            q=np.exp(1j*wave*h)
            mass=(2+q.real)/3
            em=h*np.diag([1,mass,mass])
            bm=np.diag([mass,1,1])/h
            curl=np.zeros((3,3),complex)
            curl[2,1],curl[1,2]=q-1,1-q
            model=SimpleNamespace(h=h,k=wave,ne=3,nf=3,ME=em,MB=bm,C=curl,sites=lattice("gauss"),
                  gather=np.array([np.diag([1,1-p[0]+p[0]*q,1-p[0]+p[0]*q])/h for p in lattice("gauss")]))
        elif nodal:
            model=SimpleNamespace(h=h,k=wave,sites=lattice("gauss"))
        else:
            model=EdgeFace(h,wave,lattice("gauss"))
        op,_=generator(model,native=nodal)
        ne,nf=(3,3) if nodal else (model.ne,model.nf)
        if vacuum:
            op=op[:ne+nf,:ne+nf]
        om,ix,v=physical_mode(op,guess)
        if vacuum:
            # Both transverse polarizations have the same frequency.
            # Pick the eigenvector with E_y support used by this probe.
            equal=np.flatnonzero(abs(om.real-om[ix].real)<1e-10)
            if nodal or method=='whole-edge':
                ix=equal[np.argmax(abs(v[1,equal]))]
            else:
                ix=equal[np.argmax([sum(abs(v[i,j]) for i,key in enumerate(model.ekeys)
                                         if key[0]==1) for j in equal])]
        e,b=v[:ne,ix],v[ne:ne+nf,ix]
        if nodal:
            ratio=b[2]*(1+np.exp(-1j*wave*h))/(2*e[1])
        elif method=='whole-edge':
            ratio=b[2]/(h*e[1])
        else:
            # At a node E_y is single valued. B_z may have a left/right
            # jump. The fixture samples the right-hand cell at x=0.
            pos=np.array([0.,.5,.5])
            e_point=sum(ph*e[i]*edge_value(edge,pos,h)[1]
                        for edge,(i,ph) in zip(model.edges,model.emap))
            b_point=sum(ph*b[i]*face_value(face,pos,h)[2]
                        for face,(i,ph) in zip(model.faces,model.fmap))
            ratio=b_point/e_point
        frequency.append(2/dt*np.arctan(dt*om[ix].real/2))
        impedance.append(ratio)
    return np.array(frequency),k,np.array(impedance)


def continuum_history(vacuum, dt, steps, amplitude, centre=DEFAULT_CENTRE, probe_planes=DEFAULT_PROBES):
    t=dt*np.arange(steps+1)
    result=np.zeros((len(t),len(probe_planes),6))
    for k,w,b,e,_ in modes(vacuum,amplitude,centre):
        ph=np.exp(1j*(k*np.array(probe_planes,dtype=float)[None,:]-w*t[:,None]))
        result[:,:,:3]+=(ph[:,:,None]*e).real
        result[:,:,5]+=(ph*b).real
    return result


def directions(fields,dt,frequency,z):
    """Separate the signed magnetic signals. Retain the edge probe's phase."""
    if np.any(np.diff(frequency)<=0) or np.min(z.real)<=0:
        raise ValueError("invalid directional calibration")
    n=len(fields)
    length=1 << (8*n-1).bit_length()
    frequencies=2*np.pi*np.fft.rfftfreq(length,dt)
    transform=np.fft.rfft(fields,n=length,axis=0)
    edges=frequency[[0,1,-2,-1]]
    low=np.clip((frequencies-edges[0])/(edges[1]-edges[0]),0,1)
    high=np.clip((edges[-1]-frequencies)/(edges[-1]-edges[-2]),0,1)
    taper=.5-.5*np.cos(np.pi*np.minimum(low,high))
    sample=np.clip(frequencies,frequency[0],frequency[-1])
    impedance=PchipInterpolator(frequency,z.real)(sample)+1j*PchipInterpolator(frequency,z.imag)(sample)
    e,b=transform.T
    # For exp(+ikx-iwt) the positive temporal FFT coefficient is
    # its conjugate. At a real probe the counterpropagating impedance
    # is -conj(Z) in the travelling-wave convention.
    plus=impedance.conj()*(b+impedance*e)/(2*impedance.real)
    spectrum=np.column_stack((plus,b-plus))*taper[:,None]
    # Keep the analytic time trace for the carrier fit. Correlating a
    # real finite window with exp(+i omega t) also admits part of the
    # conjugate pole and biases an otherwise pure phase change.
    analytic=np.fft.ifft(2*spectrum,n=length,axis=0)[:n].conj()
    return analytic


def observe(method,mesh,vacuum,dt,history,*,calibrator=calibration):
    """Measure first entrance and exit echoes and forward transmission."""
    coarse=.5 if mesh in ('fine','mixed-fine') else 1.
    inner=coarse/2 if mesh.startswith('mixed') else coarse
    freq,k,z=calibrator(method,coarse,vacuum,dt)
    fi,ki,zi=calibrator(method,inner,vacuum,dt)
    wc=np.interp(np.pi/16,k,freq)
    k_inner=float(PchipInterpolator(fi,ki)(wc))
    group=1. if vacuum else .152978
    t=dt*np.arange(len(history))
    flight=t*group
    amplitudes=[]
    for p,(arrival,reference) in enumerate(zip(((64,128),(128,192),(224,224)),
                                                ((freq,z),(fi,zi),(freq,z)))):
        fields=directions(history[:,p,[1,5]],dt,*reference)
        incident=[]
        for d,centre in enumerate(arrival):
            if flight[-1]<centre+40:
                raise ValueError("linked run ends before a packet measurement window")
            use=abs(flight-centre)<=40
            time_window=tukey(np.count_nonzero(use),alpha=.25)
            trace=fields[use,d]
            incident.append((np.sqrt(np.dot(time_window,trace.real**2)),
                             np.dot(time_window*trace,np.exp(1j*wc*t[use]))))
        amplitudes.append(incident)
    upstream,inside,downstream=amplitudes
    a,b=upstream[0],inside[0]
    if abs(a[1])<1e-14 or abs(b[1])<1e-14:
        raise ValueError("unresolved incident wave")
    trans=downstream[0][1]/a[1]
    c_k=wc if vacuum else brentq(lambda wave:continuum(wave)[1]-wc,.14,.26)
    ref=(upstream[1][1]/a[1]*np.exp(-64j*np.pi/16),
         inside[1][1]/b[1]*np.exp(-64j*k_inner))
    return dict(entrance=upstream[1][0]/a[0],exit=inside[1][0]/b[0],
                carriers=[[r.real,r.imag] for r in ref],transmission=[trans.real,trans.imag],
                continuum_phase=float(np.angle(trans*np.exp(-160j*c_k))),
                downstream_backward=downstream[1][0]/downstream[0][0])


def observer_control(method,vacuum,dt,steps,*,calibrator=calibration):
    """Co-arriving signed signals, at the actual two local impedances."""
    speed=1. if vacuum else .152978
    t=dt*np.arange(steps+1)
    test=np.zeros((len(t),3,6))
    shifted=np.zeros_like(test)
    delay=.06
    targets=[.0099,-.0099]
    for p,(h,fc,bc,reflection) in enumerate(((1.,64,128,targets[0]),
                                             (.5,128,192,targets[1]),
                                             (1.,224,224,.0099))):
        f,k,z=calibrator(method,h,vacuum,dt)
        take=(k>=4*2*np.pi/256-1e-15)&(k<=12*2*np.pi/256+1e-15)
        for centre,coefficient,sgn in ((fc,1.,1),(bc,reflection,-1)):
            carrier=np.exp(-1j*(t-centre/speed)[:,None]*f[take])
            w=np.array([comb(8,i)/256 for i in range(9)])
            bz=coefficient*w
            ey=bz/(z[take] if sgn==1 else -z[take].conj())
            test[:,p,1]+=(carrier@ey).real
            test[:,p,5]+=(carrier@bz).real
            phase=np.exp(1j*delay) if p==2 and sgn==1 else 1.
            shifted[:,p,1]+=(carrier@(phase*ey)).real
            shifted[:,p,5]+=(carrier@(phase*bz)).real
    measured=observe(method,'mixed',vacuum,dt,test,calibrator=calibrator)
    measured['max_error']=max(abs(measured[i]-.0099) for i in ('entrance','exit','downstream_backward'))
    changed=observe(method,'mixed',vacuum,dt,shifted,calibrator=calibrator)
    ratio=complex(*changed['transmission'])/complex(*measured['transmission'])
    measured['planted_phase_error']=float(abs(np.angle(ratio)-delay))
    return measured

#!/usr/bin/env python3
"""Independent B6 frame, signed source and finite-exchange reference.

All values are SI. The physical source uses the reviewed candidate equations
in a uniform stationary proton plasma. Production kernels and native output
are absent. The historical G normalization belongs to its separate receipt.
"""

import argparse
from bisect import bisect_right
from decimal import Decimal as D, localcontext
from hashlib import sha256
import json
import math
from pathlib import Path
import struct

import b6_legacy_reference as v1
import b6_legacy_slab_reference as slab

RECEIPT = slab.HERE / "b6_legacy_closure_candidate.json"
# This is a reference convergence criterion. It applies to the independent
# differentiable shell integral, before any linked rate estimator is scored.
RATE_RTOL = 2e-10
SPEED_CELLS = 64


def positive_neighbors(x):
    """Return exact decimals for the adjacent positive binary64 values."""
    # Positive finite binary64 has the same ordering as its unsigned
    # encoding. This also supports the Python 3.8 reference environment.
    bits, = struct.unpack(">Q", struct.pack(">d", float(x)))
    return tuple(D.from_float(struct.unpack(">d", struct.pack(">Q", bits+delta))[0])
                 for delta in (-1,1))


def integrate(rule, low, high, f):
    """Gauss-Legendre quadrature on a smooth SI interval."""
    if high <= low:
        return 0.0
    midpoint, half = (high+low)/2, (high-low)/2
    return half*math.fsum(w*(f(midpoint-half*x)+f(midpoint+half*x)) for x, w in rule)


def smooth_source(base, fixture, order):
    """Project Eq. (10) and independently integrate the pitch-energy moment."""
    sc = base["candidate_shell"]
    field, n, volume = (float(base["cell"][k]) for k in ("field_t", "number_density_per_m3", "volume_m3"))
    mass, q = (float(fixture["physical_proton"][k]) for k in ("mass_kg", "charge_c"))
    c, mu0 = (float(base["constants_si"][k]) for k in ("c_m_per_s", "mu0_h_per_m"))
    rho = n*mass
    va = field/math.sqrt(mu0*rho)
    ga = 1/math.sqrt(1-(va/c)**2)
    omega = q*field/mass
    v0 = float(sc["wave_frame_speed_m_per_s"])
    width = v0/10
    epsilon, count_density, seed = (float(sc[k]) for k in
        ("pitch_anisotropy", "wave_frame_sep_density_per_m3", "branch_magnetic_energy_j"))
    lo, hi = map(float, fixture["band_per_m"])
    ell = float(fixture["bendover_m"])
    grid = base["legacy_grid"]
    with localcontext() as ctx:
        ctx.prec = 45
        rule = [(float(x), float(w)) for x, w in slab.gauss_rule(order)]
        _, edges = v1.centers_and_edges(D(grid["min_k_per_m"]), D(grid["max_k_per_m"]), grid["centers"])

    def g(x):
        # The smooth compact shell specified by §9.4, in units of width.
        return math.exp(-1/(1-x*x)) if abs(x) < 1 else 0.0

    def shape(k):
        return (1+(k*ell)**2)**(-5/6)

    def quad_speed(f, lower=-1.0, upper=1.0):
        # Split at the speed reconstruction cells. This also resolves the
        # narrow smooth edges of the profile without extending its support.
        cuts = [lower]+[x for x in boundaries if lower < x < upper]+[upper]
        return math.fsum(integrate(rule, a, b, f) for a, b in zip(cuts, cuts[1:]))

    boundaries = [-1+2*j/SPEED_CELLS for j in range(SPEED_CELLS+1)]
    # Composite normalization independent of the native edges. In x=k*ell
    # the panel width is at most 1/2, including across the bendover.
    panels = math.ceil(2*ell*(hi-lo))
    shape_norm = math.fsum(integrate(rule, lo+(hi-lo)*i/panels, lo+(hi-lo)*(i+1)/panels, shape)
                           for i in range(panels))
    norm = width*quad_speed(lambda x: (v0+width*x)**2*g(x))
    derivative_factor = count_density*epsilon/(4*math.pi*norm)
    source_factor = math.pi**2*q*field/(rho*va*ga)
    # At fixed speed, F_rec has the angular slope 3M/C exactly. The speed
    # reconstruction takes the v²-weighted average of g in each cell.
    g_cells = [integrate(rule, a, b, lambda x: (v0+width*x)**2*g(x)) /
               integrate(rule, a, b, lambda x: (v0+width*x)**2)
               for a, b in zip(boundaries, boundaries[1:])]

    def threshold_x(k):
        # k' = k/gamma_A and a(v)=Omega/(gamma_v*v). Invert a(v)=k'.
        u = ga*omega/k
        return (u/math.hypot(1, u/c)-v0)/width

    results = []
    for j, (left, right) in enumerate(zip(edges, edges[1:])):
        lower, upper = max(lo, float(left)), min(hi, float(right))
        if upper <= lower:
            continue
        wave_integral = integrate(rule, lower, upper, shape)
        minimum = max(-1.0, threshold_x(upper))
        break_at = threshold_x(lower)
        spans = [] if minimum >= 1 else [(minimum, break_at), (break_at, 1.0)] if minimum < break_at < 1 else [(minimum, 1.0)]

        def k_moment(x):
            v = v0+width*x
            a_host = ga*omega*math.sqrt(1-(v/c)**2)/v
            return v**3*integrate(rule, max(lower, a_host), upper,
                                  lambda k: shape(k)*(a_host/k)*(1-(a_host/k)**2))

        def mu_moment(x):
            v = v0+width*x
            gamma_v = 1/math.sqrt(1-(v/c)**2)
            # Eq. (9) in the wave frame, with total wave spectral density
            # W'(k')=W(k)/gamma_A. Density integrates to W/gamma_A².
            # The plasma-frame kinetic change per unit pitch is
            # gamma_A*v_A*p'. In the host measure the trajectory clock
            # dt'/dt=E'/E cancels d³p/d³p'=E/E'. Integration by parts
            # therefore gives 2π v² * gamma_A*v_A*p' * D' * dF/dmu.
            a_prime = omega/(gamma_v*v)
            low_mu, high_mu = ga*a_prime/upper, min(1, ga*a_prime/lower)
            amplitude = math.pi*omega/(2*gamma_v*rho*va**2)
            def diffusion(mu):
                kp = a_prime/mu
                wave_total_prime_per_kp = 2*seed*shape(ga*kp)/(volume*shape_norm*ga)
                return amplitude*(1-mu*mu)*kp*wave_total_prime_per_kp
            return (2*math.pi*v*v*ga*va*gamma_v*mass*v
                    *integrate(rule, low_mu, high_mu, diffusion))

        def speed_integral(f):
            return width*math.fsum(quad_speed(f, a, b) for a, b in spans)

        exact = source_factor*derivative_factor*speed_integral(lambda x: g(x)*k_moment(x))/wave_integral
        reconstructed = source_factor*derivative_factor*speed_integral(
            lambda x: g_cells[min(SPEED_CELLS-1, bisect_right(boundaries, x)-1)]*k_moment(x))/wave_integral
        # |dg/dx| <= 8 e^-2, from maximizing y² e^-y for y=1/(1-x²).
        # The reconstruction is a positive weighted average on its cell.
        # Integrating the resulting pointwise envelope gives a rigorous
        # speed reconstruction bound with the same positive resonant kernel.
        envelope = (8*math.exp(-2)*2/SPEED_CELLS * source_factor*derivative_factor
                    *speed_integral(k_moment)/wave_integral)
        fraction = wave_integral/shape_norm
        moment = derivative_factor*volume*speed_integral(lambda x: g(x)*mu_moment(x))
        v1.require(abs(moment-2*seed*fraction*exact) <= RATE_RTOL*abs(moment),
                   "Eq. (9) pitch-energy moment disagrees with Eq. (10) wave growth")
        v1.require(abs(reconstructed-exact) <= envelope*(1+RATE_RTOL),
                   "speed reconstruction exceeded its pointwise derivative envelope")
        results.append({"bin": j, "fraction": fraction, "rate": exact,
                        "reconstructed": reconstructed, "speed_error_bound": envelope,
                        "reconstruction_sign_certified": exact > envelope,
                        "particle_loss_j_per_s": moment})
    v1.require(abs(math.fsum(row["fraction"] for row in results)-1) <= RATE_RTOL,
               "smooth-shell grid lost wave energy")
    integrated = math.fsum(row["rate"]*row["fraction"] for row in results)
    bound = math.fsum(row["speed_error_bound"]*row["fraction"] for row in results)
    v1.require(integrated > bound, "integrated signed rate unresolved against the speed envelope")
    # At each speed the two occupied pitch intervals have equal width L.
    # Their count-preserving plateau changes the first moment by -eps L³/12.
    # Integrate that signed energy budget with the actual smooth speed
    # measure v² g(v) dv. The ratio to the initial slope sizes a future
    # benchmark and leaves the time-dependent relaxation for B11.
    def relaxed_shell_energy(x):
        v = v0+width*x
        gamma_v = 1/math.sqrt(1-(v/c)**2)
        k_scale = ga*omega/(gamma_v*v)
        span = max(0.0,min(1,k_scale/lo)-k_scale/hi)
        return v*v*g(x)*ga*va*mass*gamma_v*v*span**3

    available = width*quad_speed(relaxed_shell_energy)*volume*count_density*epsilon/(12*norm)
    v1.require(available > 0, "smooth shell has no connected resonant population")
    # Harmonic signs have equal rates for this constant-in-pitch derivative.
    # The two circular harmonics each carry half the seed energy. The
    # moment above uses one side with the full seed to give their equal sum.
    return {"populated_bins": results, "integrated_rate_per_s": integrated, "speed_error_bound_per_s": bound,
            "total_relaxation_budget_j": available, "initial_slope_budget_time_s": available/(2*seed*integrated),
            "rates_by_branch": {branch: {"growth": integrated, "damping": -integrated, "wave_frame_null": 0}
                                for branch in ("forward", "backward")}}


def frame_exposure(base, fixture):
    """Check exact boosts, Jacobian-weighted residence, and bin decisions."""
    c = D(base["constants_si"]["c_m_per_s"])
    mu0 = D(base["constants_si"]["mu0_h_per_m"])
    B, n = (D(base["cell"][k]) for k in ("field_t", "number_density_per_m3"))
    m, q = (D(fixture["physical_proton"][k]) for k in ("mass_kg", "charge_c"))
    va = B/(mu0*n*m).sqrt()
    ga = v1.gamma(va, c)
    v = D(base["candidate_shell"]["wave_frame_speed_m_per_s"])
    gp = v1.gamma(v,c)
    p = gp*m*v
    rest = m*c*c
    E = gp*rest
    tolerance = D("1e-46")
    table = {}
    for sigma in (-1, 1):
        for line_to_field in (-1, 1):
            U = sigma*va
            # Two equal weights at ±1/sqrt(3) integrate the isotropic
            # number and first pitch moment. On a host equal-time slice
            # d³p/d³p' = E_host/E'. Residence dt'/dt is its reciprocal.
            host_count = primed_count = primed_pitch = D(0)
            for sign in (-1, 1):
                mu = sign/D(3).sqrt()
                host_energy = ga*(E+U*sigma*p*mu)
                p_line = line_to_field*ga*(sigma*p*mu+U*E/(c*c))
                field_momentum = line_to_field*p_line
                relative_energy = ga*(host_energy-U*field_momentum)
                relative_p = ga*(field_momentum-U*host_energy/(c*c))
                jac = host_energy/E
                clock = ga*(1-U*field_momentum/host_energy)
                v1.close(relative_energy/E, D(1), tolerance, "wave-frame energy boost")
                v1.close(sigma*relative_p/p,mu,tolerance,"line-to-field pitch round trip")
                v1.close(jac*clock,D(1),tolerance,"host measure and trajectory clock")
                host_count += jac/2
                primed_count += jac*clock/2
                primed_pitch += jac*clock*mu/2
            v1.close(host_count,ga,tolerance,"isotropic wave-frame density on host slice")
            v1.close(primed_count,D(1),tolerance,"recovered wave-frame density")
            v1.close(primed_pitch,D(0),tolerance,"boosted isotropic null")
            v1.require(ga != 1, "fixture does not exercise a nontrivial boost")
            table[f"sigma_{sigma}_line_sign_{line_to_field}"] = {"host_count_ratio": ga,
                                                                "recovered_count": D(1),
                                                                "recovered_first_moment": D(0)}
    # The host cell boundary is x=0. One orbit travels from -3 to +7 m
    # in 2 s. Its exposure is one count-time contribution per cell,
    # normalized using V_cell*dt_host. Subdividing on either side and
    # splitting weight leave the same Jacobian-weighted occupancy.
    host_speed = D(5)
    clock = ga*(1-va*host_speed/(c*c))
    def residence(intervals, count, volumes, measure=D(1)):
        amounts = [D(0), D(0)]
        for start, finish in intervals:
            start, finish = min(start,finish), max(start,finish)
            amounts[0] += count*max(D(0), min(D(0),finish)-start)/host_speed/(2*volumes[0])
            amounts[1] += count*max(D(0), finish-max(D(0),start))/host_speed/(2*volumes[1])
        return [x*measure for x in amounts]
    whole = [(D(-3),D(7))]
    split = [(D(-3),D(-1)),(D(-1),D(2)),(D(2),D(7))]
    volumes = [D(3),D(7)]
    occupancy = residence(whole,10,volumes)
    v1.require(occupancy == residence(split,10,volumes) == [D("0.6")*D(5)/3,D("1.4")*D(5)/7],
               "crossing residence or time normalization")
    v1.require([a+b for a,b in zip(residence(split,3,volumes),residence(split,7,volumes))] == occupancy,
               "split represented counts changed occupancy")
    v1.require(residence(whole,20,[2*x for x in volumes]) == occupancy and
               residence(whole,10,[2*x for x in volumes]) == [x/2 for x in occupancy],
               "volume and density scaling")
    primed_occupancy = residence(split,10,volumes,clock)
    v1.require(primed_occupancy == residence(whole,10,volumes,clock) and primed_occupancy != occupancy,
               "trajectory-clock and cell split control")
    uneven_volumes = [D(3),D(14)]
    reflected = [(-x0,-x1) for x0,x1 in split]
    v1.require(residence(reflected,10,list(reversed(uneven_volumes))) == [D("0.5"),D(1)],
               "reversed line residence")
    # Classify before rounding input k into a storage bin. The physical
    # band is inclusive. Internal intervals are half-open to the right.
    lo, hi = map(D, fixture["band_per_m"])
    grid = base["legacy_grid"]
    _, edges = v1.centers_and_edges(D(grid["min_k_per_m"]), D(grid["max_k_per_m"]), grid["centers"])
    mid = next(x for x in edges if lo < x < hi)
    probes = {}
    def lookup(k):
        return bisect_right(edges,k)-1 if lo <= k <= hi else None
    for name,boundary in (("support_low",lo),("interior_edge",mid),("support_high",hi)):
        lower, upper = positive_neighbors(boundary)
        point = [lookup(k) for k in (lower,boundary,upper)]
        if name == "support_low":
            v1.require(point == [None,lookup(lo),lookup(lo)],name)
        elif name == "support_high":
            v1.require(point == [lookup(hi),lookup(hi),None],name)
        else:
            v1.require(point == [lookup(mid)-1,lookup(mid),lookup(mid)],name)
        probes[name] = {"binary64_neighbors": [float(lower).hex(), float(upper).hex()], "bins": point}
    # The two extreme pitches are resolved via k_host=gamma_A*|q|B/(p*|mu|).
    # A zero pitch has no finite cyclotron resonance.
    mu_gap = ga*q*B/(gp*m*v*hi)
    v1.require(0 < mu_gap < 1, "no finite resonance gap")
    # Zero pitch yields no finite resonance. A nonzero pitch below the
    # gap would require power above the highest physical wavenumber.
    def pitch_bin(mu):
        return lookup(ga*q*B/(p*abs(mu))) if mu else None
    v1.require(pitch_bin(D(0)) is None and pitch_bin(mu_gap/2) is None and
               pitch_bin(D(1)) is not None,"resonance gap or false exterior clamp")
    return {"wave_time_over_host_time": 1/ga, "wave_k_over_host_k": 1/ga,
            "magnetic_density_ratio": 1/(ga*ga), "frame_controls": table,
            "crossing_cell_occupancies_per_m3": occupancy,
            "crossing_wave_frame_occupancies_per_m3": primed_occupancy, "band_probes": probes,
            "exact_boost_shell_pitch_gap": mu_gap}


def exchange_and_transport(base, fixture):
    """Independent one-orbit transaction and straight-tube B7 reference."""
    m = D(fixture["physical_proton"]["mass_kg"])
    q = D(fixture["physical_proton"]["charge_c"])
    c = D(base["constants_si"]["c_m_per_s"])
    mu0 = D(base["constants_si"]["mu0_h_per_m"])
    B, n = (D(base["cell"][k]) for k in ("field_t", "number_density_per_m3"))
    va = B/(mu0*n*m).sqrt()
    ga = v1.gamma(va,c)
    v = D(base["candidate_shell"]["wave_frame_speed_m_per_s"])
    p = v1.gamma(v,c)*m*v
    E_prime = v1.gamma(v,c)*m*c*c
    mu = D("0.6")
    a = ga*q*B/p
    kmin,kmax = map(D,fixture["band_per_m"])
    grid = base["legacy_grid"]
    _, edges = v1.centers_and_edges(D(grid["min_k_per_m"]),D(grid["max_k_per_m"]),grid["centers"])
    bin_id = bisect_right(edges,a/mu)-1
    records = {}
    worst_encoded_error = D(0)

    def encoded_k(e, p_parallel, pitch):
        # Emulate binary64 native velocity storage. Use the stable form of
        # kinetic energy to recover its small change above the rest energy.
        v_parallel = D.from_float(float(c*c*p_parallel/e))
        v_normal = D.from_float(float(c*c*p*(1-pitch*pitch).sqrt()/e))
        beta2 = (v_parallel*v_parallel+v_normal*v_normal)/(c*c)
        gamma = 1/(1-beta2).sqrt()
        return m*c*c*gamma*gamma*beta2/(gamma+1)

    for model in ("integrated","resolved"):
        lo,hi = (kmin,kmax) if model == "integrated" else (max(kmin,edges[bin_id]),min(kmax,edges[bin_id+1]))
        lower,upper = a/hi,min(D(1),a/lo)
        v1.require(lower < mu < upper,"initial pitch outside recipient interval")
        # At exact endpoints keep the side's half-open bin policy.
        # k=hi is the lower pitch endpoint, so it is open at an interior
        # bin high edge and closed at the top of the physical support.
        low_open = model == "resolved" and hi < kmax
        for weight in (D("1e11"),D("3e11")):
            scale = weight*ga*va*p
            grow, receive = scale*(mu-lower), scale*(upper-mu)
            for seed in (receive/4,receive):
                damping = min(2*seed,receive)
                def propose(request, eligible=True):
                    # request is total wave J. Validate everything before
                    # assigning either output. At a feasible pitch endpoint
                    # compute the remainder exactly rather than clipping.
                    if request == 0:
                        return "zero", mu, seed
                    if not eligible or request > grow or (request == grow and low_open) or -request > damping:
                        return "unresolved", mu, seed
                    target = lower if request == grow else upper if request == -receive else mu-request/scale
                    after = seed+request/2
                    return "accepted", target, after
                observed = {}
                for label,sign,capacity in (("growth",1,grow),("damping",-1,damping)):
                    below,above = positive_neighbors(capacity)
                    v1.require(below < capacity < above,"binary64 capacity neighbors fail to straddle exact value")
                    for endpoint,value in (("half",capacity/2),("below",below),("exact",capacity),("above",above)):
                        request = sign*value
                        status,target,after = propose(request)
                        want = "unresolved" if endpoint == "above" or (label == "growth" and low_open and endpoint == "exact") else "accepted"
                        v1.require(status == want,"capacity or endpoint control")
                        if status == "accepted":
                            v1.require(lower <= target <= upper and after >= 0,
                                       "accepted transfer exceeded the connected pitch or wave budget")
                            for sigma in (-1,1):
                                def encode(z):
                                    return ga*(E_prime+va*p*z),ga*sigma*(p*z+va*E_prime/(c*c))
                                e0,p0 = encode(mu)
                                e1,p1 = encode(target)
                                v1.close(ga*(e1-sigma*va*p1)/E_prime,D(1),D("1e-46"),"elastic orbit")
                                v1.close(weight*(e1-e0), -request, D("1e-46"), "readback exchange")
                                v1.close(weight*sigma*va*(p1-p0), -request,D("1e-46"),"signed momentum invariant")
                                k0,k1 = encoded_k(e0,p0,mu),encoded_k(e1,p1,target)
                                encoded_error = abs(weight*(k1-k0)+request)
                                epsilon64 = D(2)**-52
                                v1.require(encoded_error <= 64*epsilon64*weight*(k0+k1),
                                           "encoded velocity energy readback")
                                worst_encoded_error = max(worst_encoded_error,encoded_error)
                            v1.close(weight*(e1-e0)+2*(after-seed),D(0),D("1e-46"),"magnetic energy ledger")
                        else:
                            v1.require(target == mu and after == seed,"atomic refusal")
                        observed[label+"_"+endpoint] = {"status":status,"request_total_j":request,"pitch":target,"wave_j":after}
                v1.require(propose(grow/2,False)==("unresolved",mu,seed) and propose(0)==("zero",mu,seed),
                           "empty recipient and zero-new-source controls")
                # Two coincident halves get the same pitch change when the
                # requested energy and represented particle count both halve.
                v1.close(mu-(grow/4)/(scale/2),mu-(grow/2)/scale,D("1e-46"),"split-count pitch")
                request = grow/2
                for wrong_payment in (request/2,2*request):
                    v1.require(abs(request-wrong_payment)>D("1e-15"),
                               "factor-one or duplicated-weight control unresolved")
                records[f"{model}_{weight}_{'wave_limited' if 2*seed<receive else 'pitch_limited'}"] = observed
    # Translate a compact unit energy density on [0,1] m by 1/4 m.
    # Integrate intersected intervals per cell and verify signed face
    # accounting for both propagation directions independently of any PIC grid.
    shifted = {}
    for sigma in (-1,1):
        profile_low = D(sigma)/4
        profile_high = 1+profile_low
        cells = [max(D(0),min(D(i+1),profile_high)-max(D(i),profile_low)) for i in (-1,0,1)]
        v1.require(sum(cells)==1 and cells[1]==D("0.75") and cells[1+sigma]==D("0.25"),
                   "sign of advected characteristic")
        shifted[str(sigma)] = {"cell_magnetic_j":cells,"signed_magnetic_j_across_face":D(sigma)/4,
                               "time_s":1/(4*va)}
    return {"resolved_bin":bin_id,"transactions":records,"characteristic":shifted,
            "worst_encoded_velocity_readback_error_j":worst_encoded_error}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("generate","verify"))
    parser.add_argument("--receipt", type=Path, default=RECEIPT)
    args = parser.parse_args()
    base = json.loads(slab.BACKGROUND.read_text())
    fixture = json.loads(slab.FIXTURE.read_text())
    try:
        refined = smooth_source(base,fixture,32)
        for order in (16,24):
            check = smooth_source(base,fixture,order)
            for first,second in zip(check["populated_bins"],refined["populated_bins"]):
                v1.require(first["bin"]==second["bin"],"spectral partition changed under refinement")
                for key in ("fraction","rate","reconstructed","speed_error_bound","particle_loss_j_per_s"):
                    v1.require(abs(first[key]-second[key]) <= RATE_RTOL*abs(second[key]),
                               f"smooth-shell refinement {order}, bin {first['bin']}, {key}")
            v1.require(abs(check["total_relaxation_budget_j"]-refined["total_relaxation_budget_j"]) <=
                       RATE_RTOL*refined["total_relaxation_budget_j"],"smooth-shell pitch budget convergence")
        with localcontext() as ctx:
            ctx.prec = 60
            frame = frame_exposure(base,fixture)
            exchange = exchange_and_transport(base,fixture)
        inputs = (Path(__file__),Path(v1.__file__),Path(slab.__file__),slab.BACKGROUND,slab.FIXTURE,slab.RECEIPT)
        result = {"schema":1,"scope":"B6 independent source and manufactured transaction reference",
                  "inputs_sha256":{p.name:sha256(p.read_bytes()).hexdigest() for p in inputs},
                  "relative_reference_convergence":RATE_RTOL,"speed_cells":SPEED_CELLS,
                  "smooth_shell":refined,"frame_and_exposure":v1.serialize(frame),
                  "exchange_and_transport":v1.serialize(exchange)}
        text = json.dumps(result,indent=2,sort_keys=True)+"\n"
        if args.command == "generate":
            with args.receipt.open("x") as target:
                target.write(text)
        else:
            v1.require(args.receipt.read_text()==text,"closure reference receipt changed or is stale")
        print(f"PASS B6 closure reference {args.command}: {args.receipt}")
        return 0
    except (OSError,ValueError,ArithmeticError) as error:
        print(f"ERROR B6 closure reference: {error}")
        return 1


if __name__ == "__main__":
    raise SystemExit(main())

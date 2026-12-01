"""Freeze the approved A3 fixtures before running the constrained kernel.

From the AMPS root, run
  /usr/bin/python3 -B srcSEP/validation/physics/freeze_a3_two_bin_reference.py
The script prints the C++ header to stdout. It requires mpmath. Compare its
output to srcSEP/util/sep_finite_wave_a3_frozen.h before replacing that header.

The stored IEEE-754 binary64 geometry is deliberate. The orbit encodings below
were measured from the already approved A2 source (commit 095c2e2) using
MakeOrbitSource and the existing RC Lorentz mapping. CPython and C++ hypot
can round the wave momentum differently by one ULP. The encoded orbit here
defines the reference input, and the numerical reference links no RC or
collision code. The independent backward equation and the exact represented
pitch graph are evaluated in 70-digit arithmetic. Both encoded transfers
for each FWE14 source pitch are checked before the header is emitted.
"""

from collections import deque
import math
import struct

import mpmath as mp


def binary(hexadecimal):
    return float.fromhex(hexadecimal)


# The invariant momentum and energy are in kg m/s and J, respectively.
# Names encode the reference orbit metadata so a changed physical fixture
# cannot silently turn into a new expected result.
GAMMA = binary("0x1.00000eef0aa57p+0")
MOMENTUM = binary("0x1.3a2cdaa642087p-65")
ENERGY = binary("0x1.4b4d03721c8fap-33")
KSTAR = binary("0x1.9dbb3829ca548p-26")
AGAINST_MOMENTUM = binary("0x1.3f3da807cd96p-65")
AGAINST_ENERGY = binary("0x1.4b530d9cf2531p-33")
AGAINST_KSTAR = binary("0x1.972a954b855c7p-26")
MESHES = (64, 128, 256)


def f(z):
    return (1-z*z)/abs(z)


def sigma(z):
    # S'=1/(g f) is positive at either pitch sign.
    return -mp.sign(z)*mp.log1p(-z*z)/2


def jacobian(z):
    c = mp.mpf(299792458)
    return mp.mpf(GAMMA)**2*MOMENTUM*(mp.mpf(ENERGY)+400000*mp.mpf(MOMENTUM)*z)/(c*c)


def constraint():
    # a = w Gamma u p'/2 [magnetic J per pitch], not total wave energy.
    return 500000*mp.mpf(GAMMA)*400000*MOMENTUM


def support(ideal):
    # RC uses k_star/k in binary64. Reflecting the pitch sign reverses
    # the mapping of increasing k without changing the magnitude.
    k_edges = sorted(KSTAR/abs(z) for z in ideal)
    pitch = sorted((1 if ideal[0]>0 else -1)*(KSTAR/k) for k in k_edges)
    return k_edges, pitch


def fixtures():
    for i, ideal, low, high, initial, reflect in [
        (1, (.125,.5,1.), .25,.75,.5,0),
        (2, (.125,71/192,.5,1.), .25,.75,.5,0),
        (3, (.125,1.), .125,.75,.25,-1),
        (4, (.125,.25,.5,1.), .5,.75,.625,-1),
        (5, (.125,191/384,.5,1.), .25,.75,.5,0),
        (6, (-1.,-.5,-.125), -.75,-.25,-.5,0),
        (7, (-1.,-.5,-.25), -.75,-.5,-.625,1),
    ]:
        k_edges, edges = support(ideal)
        anchors = {
            1: lambda: ((edges[1],1/16),(.75,0)),
            2: lambda: ((edges[1],4*(mp.mpf(9)/16-mp.mpf(edges[1]))),
                        (edges[2],1/16),(.75,0)),
            3: lambda: ((.75,0),),
            4: lambda: ((edges[1],1/4),(edges[2],0),(.75,0)),
            5: lambda: ((edges[1],1/4),(edges[2],mp.mpf(1)/1536),(.75,0)),
            6: lambda: ((edges[1],1),(-.25,0)),
            7: lambda: ((edges[1],1/16),(edges[1],0)),
        }[i]()
        yield i, k_edges, edges, low, high, initial, reflect, anchors


class Model:
    def __init__(self, fixture):
        _, ks, pitches, lo, hi, start, self.reflect, anchors = fixture
        self.lo, self.hi, self.start = lo, hi, start
        self.stops = {z for z, enabled in ((lo,self.reflect!=-1),(hi,self.reflect!=1)) if enabled}
        self.edges = [lo] + [z for z in pitches if lo < z < hi] + [hi]
        self.a0, self.anchor = [], []
        charge, mu0 = mp.mpf(float("1.602176634e-19")),mp.mpf(float("1.256637062e-6"))
        for i, (left,right) in enumerate(zip(pitches,pitches[1:])):
            if right<=lo or left>=hi:
                continue
            j = len(pitches)-2-i if left>0 else i
            width = mp.mpf(ks[j+1])-mp.mpf(ks[j])
            self.a0.append(mp.pi*mu0*charge**2/(1000000*width))
            self.anchor.append(anchors[i])
        self.a = constraint()
        self.g = [self.a0[0]]
        for i in range(1,len(self.a0)):
            e = self.edges[i]
            self.g.append(self.g[-1]*self.a0[i]*self.wave(i,e)/
                          (self.a0[i-1]*self.wave(i-1,e)))

    def wave(self, i, z):
        anchor, ratio = self.anchor[i]
        return self.a*(mp.mpf(ratio)-mp.mpf(z)+mp.mpf(anchor))

    def integral_resistance(self, i, lower, upper):
        # Integral of the signed scale on the declared single-pitch piece.
        return (sigma(upper)-sigma(lower))/self.g[i]

    def lin_source_integral(self,i,lower,upper):
        # F'=M'=g J/(A0 W). J=J0+J1*z and W=a*(root-z), so the
        # forcing primitive is a logarithm plus a linear polynomial.
        anchor, ratio = self.anchor[i]
        root = mp.mpf(anchor)+ratio
        linear = jacobian(1)-jacobian(0)
        return self.g[i]/(self.a0[i]*self.a)*(
            jacobian(root)*mp.log((root-lower)/(root-upper))-linear*(upper-lower))

    def continuum(self):
        # Solve (g f T')'=-M' directly, once integrating the forcing
        # analytically. This is independent of the runtime Green integral.
        pieces = []
        for i, (left,right) in enumerate(zip(self.edges,self.edges[1:])):
            cuts = [left,self.start,right] if left<self.start<right else [left,right]
            pieces.extend((i,mp.mpf(l),mp.mpf(r)) for l,r in zip(cuts,cuts[1:]))
        resistance = left_resistance = source = weighted = left_weighted = 0
        for i,left,right in pieces:
            r = self.integral_resistance(i,left,right)
            anchor, ratio = self.anchor[i]
            root = mp.mpf(anchor)+ratio
            if root==right:
                # Resolve the logarithmic forcing at depletion by the
                # variable t=-log((root-z)/(root-left)); the reweighted
                # tail is O(t exp(-t)) and negligible above t=200.
                prefactor = self.g[i]/(self.a0[i]*self.a)
                linear = jacobian(1)-jacobian(0)
                def transformed(t):
                    delta = (right-left)*mp.exp(-t)
                    z = right-delta
                    y = source+prefactor*(jacobian(root)*t-linear*(z-left))
                    return y*delta/(self.g[i]*f(z))
                w = mp.quad(transformed,[0,1,4,16,64,128,200])
            else:
                w = mp.quad(lambda z:(source+self.lin_source_integral(i,left,z))/
                            (self.g[i]*f(z)),[left,right])
                source += self.lin_source_integral(i,left,right)
            resistance += r
            weighted += w
            if right<=self.start:
                left_resistance += r
                left_weighted += w
        if self.reflect==-1:
            return mp.mpf(1), weighted-left_weighted
        if self.reflect==1:
            return mp.mpf(1), source*left_resistance-left_weighted
        return left_resistance/resistance, weighted*left_resistance/resistance-left_weighted

    def neighbors(self,x,h):
        from bisect import bisect_left, bisect_right
        left_index = bisect_left(self.edges,x)-1
        right_index = bisect_right(self.edges,x)-1
        if x==self.lo:
            ym = x
        else:
            ym = max(self.edges[left_index],x-h)
        if x==self.hi:
            yp = x
        else:
            yp = min(self.edges[right_index+1],x+h)
        hm, hp = mp.mpf(x)-ym, mp.mpf(yp)-x
        beta = -(1+mp.mpf(x)**2)/(mp.mpf(x)*(1-mp.mpf(x)**2))
        d = lambda i: mp.mpf(float(self.wave(i,x)))*self.a0[i]*f(mp.mpf(x))/jacobian(x)
        # Eq. 4.1 and its one-sided limit, Eq. 4.3. All rates use
        # distances between the encoded binary64 target and source.
        out = []
        if hm:
            out.append((ym,d(left_index)*(2-beta*hp)/(hm*(hp+hm))))
        if hp:
            out.append((yp,d(right_index)*(2+beta*hm)/(hp*(hp+hm))))
        return out

    def discrete(self, n):
        # Build the reachable graph from binary64 target addresses, including
        # both lattices when a shared edge is not on the original lattice.
        graph = {}
        todo = deque([self.start])
        while todo:
            x = todo.popleft()
            if x in graph or x in self.stops:
                continue
            graph[x] = self.neighbors(x,1/n)
            todo.extend(y for y,_ in graph[x])
        xs = sorted(graph)
        index = {x:i for i,x in enumerate(xs)}
        rows, rhs = [], []
        for i,x in enumerate(xs):
            entries = graph[x]
            total = sum(q for _,q in entries)
            row = {i:mp.mpf(1)}
            ph = 0
            for y,q in entries:
                if y in self.stops:
                    ph += q/total*(self.reflect!=0 or y==self.hi)
                else:
                    row[index[y]] = -q/total
            rows.append(row)
            rhs.append([ph,1/total])
        # Sparse elimination of -Q P=0, -Q T=1. The scaled transient
        # generator is a nonsingular M-matrix, so pivots are positive.
        for i,row in enumerate(rows):
            pivot = row[i]
            if not pivot>0:
                raise ArithmeticError("backward chain has a nonpositive pivot")
            for j in range(i+1,len(rows)):
                other = rows[j]
                factor = other.pop(i,0)/pivot
                if not factor:
                    continue
                for k,v in row.items():
                    if k>i:
                        other[k] = other.get(k,0)-factor*v
                for col,value in enumerate(rhs[i]):
                    rhs[j][col] -= factor*value
        for i in range(len(rows)-1,-1,-1):
            for col in range(2):
                rhs[i][col] = (rhs[i][col]-sum(v*rhs[j][col]
                    for j,v in rows[i].items() if j>i))/rows[i][i]
        return rhs[index[self.start]]


def literal(value, extended=False):
    s = mp.nstr(mp.mpf(value),31) if extended else format(float(value),'.17g')
    if '.' not in s and 'e' not in s:
        s += '.0'
    return s+('L' if extended else '')


def vector(values,extended=False):
    return '{'+', '.join(literal(x,extended) for x in values)+'}'


def transfer_admissible(orbit, w, x, y, anchor_pitch, anchor_energy, depletion_root=None):
    """Check the signed SI particle and per-bin wave ledgers after encoding."""
    p, eprime, _, u = orbit
    c = 299792458
    m = mp.mpf(float("1.67262192369e-27"))
    binary_eps, work_eps = mp.mpf(2)**-52, mp.mpf(2)**-63
    a = w*mp.mpf(GAMMA)*u*p/2

    def encoded(z):
        # Reproduce only the binary64 Lorentz storage operation. Reevaluate
        # kinetic-energy changes from these momenta in high precision.
        parallel = mp.mpf(GAMMA*(p*z+u*eprime/(c*c)))
        perp = mp.mpf(p*math.sqrt((1-z)*(1+z)))
        norm = mp.sqrt((m*c)**2+parallel**2+perp**2)
        return parallel, perp, norm

    bp, bt, bn = encoded(x)
    ap, at, an = encoded(y)
    bw = mp.mpf(float(anchor_energy-a*(mp.mpf(x)-anchor_pitch)))
    aw = mp.mpf(float(anchor_energy-a*(mp.mpf(y)-anchor_pitch)))
    # A depletion node stores zero magnetic joules. Its only extra
    # allowance is the energy change over the root-to-stored displacement.
    depletion_error = 0
    if depletion_root is not None:
        aw = mp.mpf(0)
        depletion_error = abs(a*(mp.mpf(y)-depletion_root))
    elif aw <= 0:
        return False
    if bw <= 0:
        return False

    # Wave-frame elastic transfer in plasma coordinates. The particle
    # entries include represented weight w. W is half the total wave energy.
    dp = w*mp.mpf(GAMMA)*p*(mp.mpf(y)-x)
    dk, dw = u*dp, -u*dp/2
    stored_p, stored_k, stored_w = w*(ap-bp), w*c*(an-bn), aw-bw
    if not (stored_p*dp>0 and stored_k*dk>0 and stored_w*dw>0):
        return False
    boost = GAMMA*(mp.mpf(p)+abs(u)*mp.mpf(eprime)/(c*c))
    p_bound = 64*binary_eps*w*boost
    # The A2 operand bounds use binary64 storage and the campaign's binary80
    # working precision. A rounded-to-zero transfer fails the sign check
    # independently of these roundoff bounds.
    k_bound = 64*binary_eps*w*c*((abs(bp)+abs(ap)+boost)*boost+
                (abs(bt)+abs(at)+p)*p)/(an+bn)
    wave_bound = 2*binary_eps*(bw+aw)+8*work_eps*(anchor_energy+abs(dw)+bw)+depletion_error
    return (abs(stored_p-dp)<=p_bound and abs(stored_k-dk)<=k_bound and
            abs(stored_w-dw)<=wave_bound and
            abs(stored_k+2*stored_w)<=k_bound+2*wave_bound+8*work_eps*abs(dk) and
            abs(stored_p+2*stored_w/u)<=p_bound+2*wave_bound/abs(u)+8*work_eps*abs(dp))


ALONG_ORBIT = (MOMENTUM, ENERGY, KSTAR, 400000)
AGAINST_ORBIT = (AGAINST_MOMENTUM, AGAINST_ENERGY, AGAINST_KSTAR, -400000)


def one_ulp_admissible(against, above):
    # Both interior targets debit the bin on the same side of the edge.
    h, w = 1/64, 1000000
    orbit = AGAINST_ORBIT if against else ALONG_ORBIT
    p, _, k, u = orbit
    edge = k/(2*KSTAR)
    # At both pinned positive edges the binary64 bit order is the pitch
    # order. Advance exactly one encoding using Python 3.8's struct API.
    bits = struct.unpack(">Q",struct.pack(">d",edge))[0]
    x = struct.unpack(">d",struct.pack(">Q",bits+(1 if above else -1)))[0]
    targets = [edge if above else x-h, x+h if above else edge]
    hm, hp = mp.mpf(x)-targets[0], mp.mpf(targets[1])-x
    beta = -(1+mp.mpf(x)**2)/(mp.mpf(x)*(1-mp.mpf(x)**2))
    minus = (2-beta*hp)/(hm*(hm+hp))
    plus = (2+beta*hm)/(hp*(hm+hp))
    minimum_draw = mp.mpf(2)**-53
    if not (minimum_draw < plus/(minus+plus) <= 1-minimum_draw):
        return False
    a = w*mp.mpf(GAMMA)*u*p/2
    anchor_energy = abs(a)/(4 if above else 16)
    return all(transfer_admissible(orbit, w, x, y, edge, anchor_energy) for y in targets)


def preflight_partition_stencil(label, orbit, w, x, edges, stops, anchors, widths):
    # In ascending pitch order, each directed segment occupies exactly one
    # bin. At an interface the two directions use different affine ledgers.
    p, _, _, u = orbit
    a = w*mp.mpf(GAMMA)*u*p/2
    z, h = mp.mpf(x), mp.mpf(1)/64
    diffusion, lengths = [], []
    for direction in (-1, 1):
        for i, (left, right) in enumerate(zip(edges, edges[1:])):
            lo, hi = max(left, stops[0]), min(right, stops[1])
            inward = lo<x<=hi if direction<0 else lo<=x<hi
            if not inward:
                continue
            anchor_pitch, anchor_energy = anchors[i]
            limit = max(lo, z-h) if direction<0 else min(hi, z+h)
            # Test the exact affine depletion root against the edge/step
            # limit before rounding the new pitch to binary64.
            root = mp.mpf(anchor_pitch)+anchor_energy/a
            depletion = direction*a>0 and min(z, limit)<=root<=max(z, limit)
            y = float(root if depletion else limit)
            if not lo<=y<=hi or direction*(y-x)<=0 or not transfer_admissible(
                    orbit, w, x, y, anchor_pitch, anchor_energy, root if depletion else None):
                raise ArithmeticError(f"FWE14 {label}: unrepresentable leg {x.hex()} -> {y.hex()}")
            lengths.append(abs(mp.mpf(y)-z))
            # Eq. 4.1 has a common positive f(z)/J(z) factor on both sides.
            # Only the ratio of W_i/Δk_i is needed to verify the two marks.
            wave = float(anchor_energy-a*(z-anchor_pitch))
            diffusion.append(mp.mpf(wave)/widths[i])
            break
        else:
            raise ArithmeticError(f"FWE14 {label}: missing direction {direction:+d} at {x.hex()}")
    hm, hp = lengths
    beta = -(1+z*z)/(z*(1-z*z))
    minus = diffusion[0]*(2-beta*hp)/hm
    plus = diffusion[1]*(2+beta*hm)/hp
    # Both marks must be positive and selectable on the open RNG grid.
    minimum_draw = mp.mpf(2)**-53
    if min(minus, plus)<=0 or not minimum_draw < plus/(plus+minus) <= 1-minimum_draw:
        raise ArithmeticError(f"FWE14 {label}: unresolved two-sided mark at {x.hex()}")


def preflight_partition(declared):
    # FWE14 has eight positive-pitch and two negative-pitch offset cases.
    # Reconstruct canonical edges with the pinned binary64 k_star/k map.
    h = 1/64
    offsets = (h/3, h/16, 2**-20, 2**-30)
    cases = [(orbit, w, 1, strong, False) for orbit in (ALONG_ORBIT, AGAINST_ORBIT)
             for w in (1000000, 2000000) for strong in (False, True)]
    cases.extend(((ALONG_ORBIT, 1000000, -1, False, False),
                  (AGAINST_ORBIT, 2000000, -1, True, False),
                  (ALONG_ORBIT, 1000000, 1, True, True)))
    ks = declared[0][1]
    widths = [mp.mpf(upper)-lower for lower, upper in zip(ks, ks[1:])]
    for orbit, w, sign, strong_upper, nearby_depletion in cases:
        p, _, scale, u = orbit
        a = w*mp.mpf(GAMMA)*u*p/2
        edge = sign*(scale/ks[1])
        pitches = sorted(sign*min(1.0, scale/k) for k in ks)
        pitch_widths = widths[::-1] if sign>0 else widths
        factors = (1/4, 1) if strong_upper else (1, 1/4)
        anchors = [(edge, abs(a)*factor*width/widths[0])
                   for factor, width in zip(factors, pitch_widths)]
        sources = [edge]
        if nearby_depletion:
            anchors[1] = (edge+h/2, mp.mpf(0))
        else:
            sources.extend(edge+direction*offset for offset in offsets for direction in (-1, 1))
        stops = (edge-1/8, edge+1/8)
        label = f"u={u} m/s, weight={w}, pitch sign={sign:+d}, strong upper={strong_upper}"
        for x in sources:
            preflight_partition_stencil(label, orbit, w, x, pitches, stops, anchors, pitch_widths)

    # F5 starts at either shared edge of its narrow middle bin. These
    # unequal stencils are in the FWE14 ensemble alongside the offsets.
    _, ks, pitches, lower, upper, _, _, anchors = declared[4]
    widths = [mp.mpf(right)-left for left, right in zip(ks, ks[1:])][::-1]
    energies = [(float(pitch), constraint()*ratio) for pitch, ratio in anchors]
    for x in pitches[1:-1]:
        preflight_partition_stencil("F5 unequal edge", ALONG_ORBIT, 1000000, x,
                                    pitches, (lower, upper), energies, widths)


def main():
    declared = list(fixtures())
    preflight_partition(declared)
    print("""// Frozen A3.7 fixture data. Regenerate from the repository root:
// /usr/bin/python3 -B srcSEP/validation/physics/freeze_a3_two_bin_reference.py
// The reference equations and 70-digit comparison use approved encoded orbits.
// See A3_TWO_BIN_INTERFACE_PLAN.md for pre-run limits and model scope.
#ifndef SRCSEP_FINITE_WAVE_A3_FROZEN_H
#define SRCSEP_FINITE_WAVE_A3_FROZEN_H

#include "sep_finite_wave_a3_reference.h"

namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A3Frozen {
""")
    for name,value in [("Gamma",GAMMA),("MomentumKgMPerS",MOMENTUM),
                       ("EnergyJ",ENERGY),("WaveNumberScalePerM",KSTAR)]:
        print(f"constexpr double {name} = {literal(value)};")
    print("\nconst A3ReferenceFixture Fixtures[] = {")
    for _,ks,es,lo,hi,start,reflection,anchors in declared:
        print("    {"+vector(ks)+", "+vector(es)+",")
        booleans = ("true, false" if reflection==-1 else
                    "false, true" if reflection==1 else "false, false")
        print("     "+", ".join(map(literal,(lo,hi,start)))+", "+booleans+", "+
              vector((x for x,_ in anchors),True)+", "+vector((y for _,y in anchors),True)+"},")
    print("};\n\nconst A3ReferenceValues Values[] = {")
    for fixture in declared:
        model = Model(fixture)
        continuum = model.continuum()
        probability, time = zip(*(model.discrete(n) for n in MESHES))
        print("    {"+", ".join(literal(x,True) for x in continuum)+",")
        print("     "+vector(probability,True)+",")
        print("     "+vector(time,True)+"},")
    print("};\n\n// Rows are along-B and against-B. Columns are below and above the edge.")
    print("constexpr bool OneUlpAdmissible[2][2] = {")
    for against in (False,True):
        results = [str(one_ulp_admissible(against,above)).lower() for above in (False,True)]
        print("    {"+", ".join(results)+"},")
    print("};\n\n}}}}\n\n#endif")


if __name__=="__main__":
    with mp.workdps(70):
        main()

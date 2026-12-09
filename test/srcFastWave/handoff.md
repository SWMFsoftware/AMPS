# Handoff — analytic fast-wave verification for three AMPS field solvers

**9 December 2026 · Cold fixture implemented, linked smoke qualification in progress.** The open question is whether native ECSIM, edge/face ECSIM and composite-nodal ECSIM propagate the same resolved, cold compressive wave with the correct speed, polarization and damping. All three have run the *historical warm* fast-wave application. **Zero of the three has a linked accuracy verdict for the new analytic wave.** The independently checked cold launch and coarse eight-step matrix are now implemented and passing. The
fine-grid and four-period results are tracked in [STATUS.md](STATUS.md) and the [new linked campaign](../../test_output/gc_pic/analytic-fast-wave.tvIRzRNe/). The governing test specification, including the fourth review revisions, is the [analytic fast-wave proposal](ANALYTIC_FAST_WAVE_PROPOSAL.md).

## State to recover

The checkout was on `master` at `40b400ee87384bd19834c524a098204f1fcd3dd7`. The working tree contains changes beyond that commit. In particular, the proposal, both oracle modules, the periodic adapter and Fourier inverse, the comparison build deck, method input files and several solver headers were untracked at handoff. The fast-wave driver and README had tracked edits. A checkout of the commit alone will omit working code. If moving machines, carry the working sources and evidence manifests and verify their hashes in the destination. The historical campaign has separate [source](../../test_output/gc_pic/periodic-ecsim.d5Fp9aWu/final-sources.sha256), [executable](../../test_output/gc_pic/periodic-ecsim.d5Fp9aWu/executables.sha256) and [toolchain](../../test_output/gc_pic/periodic-ecsim.d5Fp9aWu/toolchain.txt) records.

| What has actually run | Result and interpretation |
|---|---|
| Historical periodic warm launch, native | The four-rank regression reproduced all six sampled species files byte for byte. The historical launch has 10% compression, thermal markers and zero initial E. [Native comparison](../../test_output/gc_pic/periodic-ecsim.d5Fp9aWu/native-after.log) |
| Same warm launch, optional methods | Each completed 60 steps on four ranks with 783,360 markers. At the final sample the magnetic fundamental was 12.42% higher than native for edge/face and 0.11% lower for nodal. The sample establishes a difference. Extracting a damping rate requires a time history and a prediction of the launch transient. [Final score](../../test_output/gc_pic/periodic-ecsim.d5Fp9aWu/fast-wave-fixed-layout-score.json) · [Common observable](../../test_output/gc_pic/periodic-ecsim.d5Fp9aWu/fast-wave-fixed-layout-observable.csv) |
| Cold continuum and linear discrete references | The cold dielectric and a seven-variable Maxwell–momentum matrix agree. The executable examples in the proposal reproduce the continuum target and all 20 rounded predictions in the five-row table. The native and nodal methods share a linear reference on this uniform equilibrium. [Derivation and executable examples](ANALYTIC_FAST_WAVE_PROPOSAL.md) |
| Cold finite-amplitude model | The fourth review ran nine offline emulations, covering three methods at three amplitudes, and archived 13 passing checks. The largest raw error at the finest point was predicted to be `1.357803e-6` for edge/face, `1.205255e-7` for native and `1.204740e-7` for nodal with the corner B gather. The modeled native–nodal difference was `5.64e-11` of the carrier. [Model output](../../test_output/gc_pic/analytic-fast-wave-proposal-review4.20261209T2101Z/checks/fast_wave_review4_checks.out) |
| Wave-scale energy control | A one-step offline contraction at the finest point gave clean defects of about `5.1e-16` and `8.9e-16` of the initial wave field energy for the shared native/nodal and edge/face linear operators. The planted magnetic-energy error was ten times the proposed allowance for each representation. Running that fault through each solver’s actual field and particle readback is still open. [Work equations and fault construction](ANALYTIC_FAST_WAVE_PROPOSAL.md#33-close-the-work-balance-on-the-wave-energy) |

## Reproduce the references locally

Run the following from the AMPS repository root. The first command checks the **post-review** proposal and the reviewed model files. The earlier proposal hash printed by the reviewer refers to the version they received. Keep the local review packets with the checkout if another machine will need that provenance.

```bash
(
set -e
sha256sum -c <<'SHA256'
873503f636d4d196249fa1fa9ea9d2f1951f7f72ab43f7600cef2e644f3045e8  test/srcFastWave/ANALYTIC_FAST_WAVE_PROPOSAL.md
b34bbe930c680f9f1bd36f22dde0213e32f2b3b439226d8705b9554488307563  test/srcFastWave/oracle/fw_bloch.py
18ab58c889761919b51be5e2d7566f985a58d192e822da1c852283f45d4f0ede  test/srcFastWave/oracle/fw_nonlinear.py
SHA256
for packet in test_output/gc_pic/analytic-fast-wave-proposal-review*/; do
  (cd "$packet" && sha256sum -c SHA256SUMS)
done
)
```

This command runs the two reviewed Python examples in their required shared namespace and compares all printed predictions with the table. It needs NumPy and SciPy. It runs from the source tree without building AMPS.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=test/srcFastWave/oracle \
  /usr/bin/python3 -B - <<'PY'
import contextlib
import io
import re
from pathlib import Path

import fw_bloch
import fw_nonlinear

card = Path("test/srcFastWave/ANALYTIC_FAST_WAVE_PROPOSAL.md")
for module in (fw_bloch, fw_nonlinear):
    assert Path(module.__file__).resolve().parent == (card.parent / "oracle").resolve()
assert fw_nonlinear.fb is fw_bloch
document = card.read_text()
examples = re.findall(r"^```python\n(.*?)^```$", document, re.M | re.S)
assert len(examples) == 2
namespace = {}
output = io.StringIO()
with contextlib.redirect_stdout(output):
    for example in examples:
        exec(compile(example, str(card), "exec"), namespace)
print(output.getvalue(), end="")
predictions = output.getvalue().splitlines()[1:]
rows = re.findall(r"^\| (?:1|1/2|1/4) \| (?:512|256|128) \|.*$", document, re.M)
assert len(predictions) == 10 and len(rows) == 5
for native, edge, row in zip(predictions[::2], predictions[1::2], rows):
    predicted = [native.split()[-2], edge.split()[-2], native.split()[-1], edge.split()[-1]]
    published = row.strip("|").replace("−", "-").split("|")[2:]
    assert list(map(float, predicted)) == list(map(float, published))
print("PASS: reproduced all 20 rounded discrete reference values")
PY
```

The [linear Bloch module](oracle/fw_bloch.py) supplies the Fourier operator, quiet sites and observation map. The [nonlinear module](oracle/fw_nonlinear.py) advances the finite-amplitude real-space reference. Both are importable libraries. The [fourth-review checker](../../test_output/gc_pic/analytic-fast-wave-proposal-review4.20261209T2101Z/checks/fast_wave_review4_checks.py) records how the nine emulations were driven and also checks wording of the proposal version under review. Use its archived output for that historical review. The four review packets document the evolution of the [discrete references and mesh](../../test_output/gc_pic/analytic-fast-wave-proposal-review.20261209T1748Z/REVIEW.md), [amplitude and quadrature](../../test_output/gc_pic/analytic-fast-wave-proposal-review2.20261209T2007Z/REVIEW.md), [finest-point calibration](../../test_output/gc_pic/analytic-fast-wave-proposal-review3.20261209T2048Z/REVIEW.md) and [upper-bound and work controls](../../test_output/gc_pic/analytic-fast-wave-proposal-review4.20261209T2101Z/REVIEW.md).

## Build and implementation entry points

| Location | What the next developer needs to do |
|---|---|
| [Application driver](main.cpp) | Add a distinct cold-case selection. Follow mesh setup, particle loading, `SetIC`, first deposit and dispatch into `PIC::TimeStep`. Preserve the warm initializer and the legacy Table input. |
| [Periodic field adapter](periodic_fields.h) | `FastWaveFields::Advance` currently checks unit cells and zero initial E and constructs the historical cochain magnetic flux. Supply physical mesh spacing, analytic initial projections and actual time levels. Revisit entity keys, metric factors, cell volume, particle weights and the [Fourier inverse](periodic_vacuum_inverse.h) together. Expose midpoint work and endpoint fields for independent readback. |
| [Field-method implementation guide](../../src/pic/ecsim/README.md) | Native and nodal use corner E and centre B. Edge/face uses oriented edge integrals and face fluxes. Use each method’s gather, transpose scatter and field-energy metric. Check native and nodal old-B gathers at displaced sites, across a stencil change and across the periodic seam in both deposit and push. |
| [Comparison build deck](../../input/test/fast-wave-periodic-methods.input) and [application build instructions](README.md#optional-full-orbit-field-method-comparison) | The existing scalar host build selects the historical application. Its runtime method names are `native`, `edge-face` and `composite-nodal`. Keep a private build tree and fixed ownership for the optional methods. Record the deck, effective method and binary hash for each run. |

For a **historical baseline** in a prepared private build tree, the native recipe is `make test_fast-wave TESTCOMPILEJOBS=12 'MPIRUN=mpiexec -n 4'`. Inspect every matching `test_fast-wave*.diff`, the process exit and six sampled files. For optional-method baseline runs, build as described in the README, create a fresh run directory with `PT/plots`, and run `OMP_NUM_THREADS=1 mpiexec -n 4 "$AMPS_EXE" --ecsim-method method.in`, where `AMPS_EXE` is the absolute path to the comparison binary. Use the three-line method block shown in the README. **The method switch continues to select the field solver.** The separate `--analytic-fast-wave` invocation and its build deck are documented in the [cold-wave README](README.md#cold-analytic-perpendicular-fast-wave). The application-entry table above describes the original implementation tasks for reference.

## Physics and discretization to preserve

| Item | Contract |
|---|---|
| Physical problem | In Gaussian NORM, $c=1$, $B_0=2$ along $+z$, $k=2\pi/32$ along $+x$. Resting, cold, collisionless full-orbit ions and electrons have $m_i/m_e=25$, charges $+1,-1$, and $n_0=6.25/(4\pi)$ per species. Use the low-frequency extraordinary branch, with phase convention $e^{ikx-i\omega t}$. |
| Analytic observables | `ω = 0.0303008429935908`, `T = 207.360082638909`, `ω/k = 0.154320926153005`, `Ex/Ey = −0.358116306869 i`, `δBz/Ey = 6.48000258247`, zero physical damping. Fit both Ey and δBz. The signed polarization tests handedness. |
| Configuration | Three periodic axes, laboratory current, Lapenta2017 push, one global step, midpoint θ = 1/2, zero grad-div blend, filters and diffusion off, Gauss correction off. Use the physical box $32\times8\times4$, `BlockCells=16,4,2`, and `InitUniformBox` with 2, 4 or 8 physical blocks per axis. This gives cubic $h=1,1/2,1/4$. The finest mesh has 512 physical and 4,096 total leaves including periodic images. |
| Quiet launch | Use eight equal-weight tensor Gauss sites per species per physical cell, no thermal draw, and deterministic global site labels. Evaluate basis-moment checks on the undisplaced labels. For each species initialize its own displacement at $x^{1/2}$ and velocity at $v^0$. Set all actual field DOFs at the documented times, including B history. Scale *every* perturbation by the same sign. Use $\lvert\delta B_z\rvert/B_0=2.5\times10^{-5}$ and $1.25\times10^{-5}$ for the half-amplitude control. |
| Observations | Save raw complex Fourier coefficients and particle-site groups, the common physical-cell volume mean and the transverse modes that symmetry forbids. Use actual locations, oriented lengths/areas and one contribution per physical owner. Opposite launch signs translate the solution by half a wavelength. Their sum checks symmetry. A separate amplitude pair measures nonlinear bias. |

## Execution order and stop conditions

1. **Build the loader and independent scorer.** Regenerate the continuum eigenvector at full precision. Independently project it onto the two DOF representations. Check mesh ownership and spacing, both species’ physical frequencies, initial fields, Gauss-site moments, signed charge and the first gathered field. The startup Gauss comparison allows 1% of the small net-charge Fourier mode after accounting for the predicted shape and half-step offset. A missing longitudinal E must trip this check. Exercise the observer on analytic traces with a wrong phase, polarization, damping, sign and a cancelling subcell fault. A receipt identifying the selected solver is essential.
2. **Run linked smoke before sizing the campaign.** On each method, use one and four ranks, $h=1$ and $1/4$, $\Delta t=T/128$, and zero, positive and negative launches for eight steps. The fine point has $c\Delta t/h=6.48$. Record memory per rank through the first push, the physical and image census, wall time, iterations, restarts and independently recomputed residual. The proposed primary solve limit is $5\times10^{-13}$ relative to the original nonzero RHS. Freeze a separate absolute rule for zero RHS. Replay the historical cases after changing the adapter. Use the observed cost, including periodic images and the 64-site sensitivity case, to choose local or cluster execution.
3. **Qualify work at wave scale.** Subtract the guide field from each magnetic DOF before its energy contraction. With $W_*$ the initial perturbation field energy, score the field defect, particle defect, residual work and accounting uncertainty against $10^{-3}(\Delta t/T)W_*$ per step. Also check accumulated energy per period and conserved mean magnetic flux. At $T/512$, a planted endpoint energy increment of $1.953125\times10^{-5}W_*$ must fail, with particle work unchanged. Exercise the clean and faulty readback for each solver. The historical total-field criterion alone permits 6.2% of $W_*$ per step at this launch amplitude.
4. **Calibrate at the finest point first.** On four ranks run signed $A$ and $A/2$ pairs for every method at $h=1/4,\Delta t=T/512$ for four periods. For the normalized complex signed history $Y(a)$, measure $L=(4/3)\|Y(A)-Y(A/2)\|$. Take differences of corresponding records before the norm. Require the entire uncertainty interval of the mandatory raw $L/M$ to lie in $[0.5,2]$, using the method’s modeled error $M$. An unresolved or disagreeing raw check withholds transfer to the other four points. A compatible secondary metric below independent resolution can be marked **transferred on an upper bound** only after raw agreement. Charge twice the modeled upper error plus the resolution floor, include the directly measured upper endpoint at calibration, and enforce the existing metric ceiling. Preserve a failed resolved comparison. [Full decision rules](ANALYTIC_FAST_WAVE_PROPOSAL.md#32-qualify-the-nonlinear-allowance-against-linked-amps)
5. **Complete the two refinement series and sensitivities.** The primary matrix is three methods × two signs × five distinct points = **30 four-rank trajectories**, including the six primary finest-point trajectories in step 4. Vary $h$ at $T/512$ and vary $\Delta t=T/128,T/256,T/512$ at $h=1/4$. Save every endpoint through $4T$. Vary half amplitude, 64 Gauss sites and a tenfold tighter solve separately at the finest point. Replicate the designated middle point on one and four ranks. Declare which middle point before execution. Use signed successive differences and their uncertainties to evaluate convergence. A difference interval containing zero gives an unresolved order.

## How to score and close the work

- **Implementation agreement.** At every run point compare the full histories with each method’s discrete prediction, including reversible beating. Proposed ceilings are $10^{-5}$ for normalized raw and common histories, polarization and per-period amplitude statistics, $10^{-6}$ for relative fitted frequency, and $10^{-8}$ for the separate forbidden transverse-mean gate. Each measured discrepancy must fit its independently supported allowance inside that ceiling. The native–nodal comparison requires its own differential budget through the two actual magnetic gathers.
- **Continuum accuracy.** The finest point must meet 0.5% in speed, 1% in complex polarization, 0.2% in signed amplitude change per period, and 0.5% in within-period excursion. Apply the full-window and per-period checks and the forbidden-component limit in §4. The allowed supporting uncertainty is at most 20% of the corresponding physical gate. An unresolved spatial order, damping floor or paired difference needs its own recorded disposition.
- **Evidence.** Use a new campaign directory under `test_output/gc_pic/`. Save the source revision and working-file hashes, actual build and method inputs, binary and oracle hashes, compiler/Python/MPI identities, layout, launch and time labels, stdout/stderr, signed histories, per-step residuals and energy ledgers, fit intervals, fault outcomes and machine-readable verdicts by method. Keep model, smoke, primary, sensitivity and fault artifacts identifiable. Archive the scorer and exact reproduction commands with the campaign.
- **Completion.** Report separate verdicts for dispatch/implementation, continuum accuracy, convergence and native–nodal agreement. PASS requires linked measurements and their support controls. A resolved scientific discrepancy is FAIL, invalid configuration or corrupt/incomplete data is ERROR, and an unavailable prerequisite or unresolved accuracy allowance is SKIPPED. Publish each method’s limiting metric even when the other methods pass. The resulting claim covers the tested uniform, cold, periodic plasma. A resolved wave crossing a refinement interface and the warm launch have separate qualification plans.

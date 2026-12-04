"""Independent controlled tests, with no access to the held-out event."""
from pathlib import Path
import json
import tempfile
import math
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "validation/physics"))
import solar_orbiter_qualification as model
import solar_orbiter_decisions as score
import solar_orbiter_inputs as inputs


def deck_and_keys():
    deck = model.controlled_deck()
    np.testing.assert_allclose([deck["upper_k_di"], deck["upper_k_rho_i"], deck["deltaB_over_B"]],
                               [.083215275, .074345684, .010026513], rtol=1e-7)
    key, digest = model.run_seed("pilot", "joint", 0, "B-live")
    if key != int(digest[:16], 16) or key == model.run_seed("score", "joint", 0, "B-live")[0]:
        raise AssertionError("invalid or duplicated pilot key")

    rows = [("pilot", "joint", 0, "B-live"), ("score", "joint", 0, "B-live")]
    assert len(model.campaign_seeds(rows, 64)) == 2
    for keys, bits in ((rows, 1), (rows+rows, 64)):
        with np.testing.assert_raises(ValueError):
            model.campaign_seeds(keys, bits)


def shell_measure():
    # Weighted boost of the collinear velocity: multiplying v_pl by the
    # host-time Jacobian cancels the velocity-addition denominator, so the
    # streaming moment evaluates to gamma_A (v_A + epsilon <v'>/3).
    rows = model.slab_particles(16, 8, prepared=-1)
    deck = model.controlled_deck()
    volume = float(deck["cell"]["volume_m3"])
    va, c = deck["alfven_m_per_s"], deck["light_speed_m_per_s"]
    ga = 1/math.sqrt(1-(va/c)**2)
    vmean = sum(r["wave_frame_probability"]*r["primed_speed_m_s"] for r in rows)
    streaming = 0.
    for index, row in enumerate(rows, start=1):
        assert row["id"] == index and row["branch"] == -1 and row["represented_count"] > 0
        u = row["primed_speed_m_s"]*row["pitch"]
        streaming -= (u+va)/(1+u*va/c**2)*row["represented_count"]/volume
    np.testing.assert_allclose(streaming, -ga*(va+.2*vmean/3), rtol=1e-13)
    np.testing.assert_allclose(sum(r["represented_count"] for r in rows)/volume,
                               ga*(1+va*.2*vmean/(3*c**2)), rtol=1e-14)


def input_admission():
    # Test schema and provenance with local text assets only. These bytes
    # are parser fixtures and are never passed to an event or physics arm.
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        path = root/"receipt.json"
        record = dict(quantity="beam_count", use="parser_test", window="control",
                      state="qualified", units="1", frame="lab", masks="all live",
                      uncertainty="deterministic", reviewer="test reader", provenance="unit fixture",
                      reason="analytic parser input", review_utc="2022-08-31T00:00:00Z",
                      valid_utc=["2022-08-31T00:00:00Z", "2022-08-31T00:01:00Z"], assets=[])
        for role in ("raw_parent", "derivation", "product", "ruling"):
            parent = root/role
            parent.write_text(role)
            record["assets"].append(dict(role=role, path=role, sha256=inputs.digest_file(parent)))
        def load(records):
            path.write_text(json.dumps(dict(schema="so-20220831-inputs-v1", records=records)))
            return inputs.read_dispositions(path, root, inputs.digest_file(path))
        assert len(load([record])) == 1
        with np.testing.assert_raises(ValueError):
            load([record, record])
        (root/"raw_parent").write_text("altered")
        with np.testing.assert_raises(ValueError):
            load([record])
        record["state"] = "externally_pending"
        assert load([record])[("beam_count", "parser_test", "control")]["state"] == "externally_pending"


def decision_projection():
    # Controlled intervals exercise exact boundaries, missing coordinates
    # and projection. These inputs are tests of decision arithmetic only.
    names = score.coordinate_names()
    assert len(set(names)) == 41
    intervals = dict.fromkeys(names, (0., 0.))
    for family in ("wave", "inner_low"):
        tau = score.TOLERANCES[family]
        intervals["A/frozen/"+family] = (tau/2, tau/2)
    intervals["A/effect/wave"] = (score.LOG_TWO, 1.2)
    decisions = score.project_intervals(intervals)
    assert len(decisions) == 15 and decisions["A/effect/wave"] == "inconclusive"
    assert decisions["A/improvement"] == {"lower": .5, "established": True}
    intervals["A/live/ratio"] = None
    decisions = score.project_intervals(intervals)
    assert decisions["A/agreement/particle"] == decisions["A/improvement"] == "SKIP"
    assert decisions["A/agreement/wave"] == "agreement"
    q = score.LOG_TWO/2
    assert not score.coordinate_budget(q, q/6, q/3, score.LOG_TWO/3, 0.)
    assert score.coordinate_budget(q, q/6, q/3, 0., q/2)
    assert [score.required_cdf_replicas(h) for h in (.02, .01, .005)] == [4612,18445,73778]
    assert score.zero_refusal_replicas() == 299

    # Two exactly soluble covariance limits. With 41 independent unit
    # Gaussian errors P(max |Z_k|<=c) = erf(c/sqrt(2))^41; if all
    # components share the same error, the exponent is one. This checks
    # that pairing survives the calibration rather than counting shared
    # readout noise 41 times. Scales differ across coordinates and every
    # other sign is reversed. The check sample is independent of the fit.
    from scipy.special import erfinv
    rng = np.random.default_rng(20220831)
    scales = np.linspace(.5, 2., len(names))
    signs = np.where(np.arange(len(names))%2, -1., 1.)
    for dimension in (1, len(names)):
        training = rng.standard_normal((12000, dimension))*signs*scales
        critical = score.calibrate_joint_maximum(training, scales)
        exact = math.sqrt(2)*erfinv(.95**(1/dimension))
        assert abs(critical-exact) < .07
        evaluation = rng.standard_normal((12000, dimension))
        coverage = np.mean(np.max(np.abs(evaluation), axis=1) <= critical)
        assert .935 <= coverage <= .965
    with np.testing.assert_raises(ValueError):
        score.calibrate_joint_maximum(np.ones((18, len(names))), scales)


def joint_onset():
    # Only the prepared branch is a B11 initial shell. In the opposite
    # frame, relative drift shifts the whole shell and changes ∂f/∂pitch.
    # In particular isotropy in + has zero + work yet finite - damping.
    reference = json.loads((model.PHYSICS/"b11_legacy_benchmark_reference.json").read_bytes())
    signed_power = json.loads((model.PHYSICS/"b6_legacy_closure_candidate.json").read_bytes())[
        "smooth_shell"]["integrated_rate_per_s"] * model.controlled_deck()["initial_magnetic_J"]
    # B11 used an absolute tolerance before the speed-integral prefactor.
    # Its two routes share this 8.19e-8 relative offset. Keep the original
    # B11 comparison under its frozen inter-reference allowance, and use
    # the better-resolved independent B6 anchor for the tight onset check.
    b11 = json.loads((model.PHYSICS/"b11_legacy_benchmark_fixture.json").read_bytes())
    np.testing.assert_allclose(model.shell_onset(1., .2, order=128)[0],
                               reference["cases"]["initial-power"]["k_j_per_s"],
                               rtol=b11["b6_quadrature_relative_allowance"], atol=0.)
    for epsilon, beta in ((.2, 0.), (-.2, 0.), (0., 0.), (.2, .3)):
        coarse = model.shell_onset(.75, epsilon, beta, order=512)
        fine = model.shell_onset(.75, epsilon, beta, order=1024)
        mirror = model.shell_onset(.25, epsilon, beta, prepared=-1, order=1024)
        np.testing.assert_allclose(fine, coarse, rtol=5e-6, atol=1e-18)
        np.testing.assert_allclose(fine, mirror[::-1], rtol=1e-13, atol=1e-22)
        # The even part of f contributes zero net magnetic onset in the
        # prepared branch with equal harmonics, but changes normalization.
        np.testing.assert_allclose(fine[0], .75*signed_power*(epsilon/.2)/(1+beta/3),
                                   rtol=2e-10, atol=1e-22)
        if epsilon == 0 and not (fine[0] == 0 and fine[1] < 0):
            raise AssertionError("wave-frame isotropy incorrectly applied to both branches")


def pitch_exit():
    # Integrate the exact sine-series heat kernel over x to give survival
    # S(t) = sum_odd 4 sin(k pi x0) exp(-k² pi² t)/(k pi). At t>=0.02
    # the omitted terms beyond k=99 are far below binary64 resolution.
    cuts = np.array([.02, .05, .10, .20])
    start = .413
    kp = np.pi*np.arange(1, 100, 2)
    exact = np.exp(-np.outer(cuts, kp**2)) @ (4*np.sin(kp*start)/kp)
    errors = [max(abs(model.exit_survival(n, start, cuts)-exact)) for n in (16, 32, 64, 128)]
    np.testing.assert_allclose(errors, [.00354321, .000874915, .000222350, .0000560000],
                               rtol=2e-5, atol=1e-11)


def doppler():
    # k = 2 pi [1,2,3]. With plasma relative flow 2 and v_A=1 m/s,
    # the (+,-) frequencies are respectively 3 and 1 times [1,2,3] Hz.
    # The [2,4] Hz band sees 1/3 of the + first bin and all the - second bin.
    edges = 2*math.pi*np.array([1., 2., 3.])
    values = [[6, 7], [8, 11]]
    result = model.wave_band_variance(edges, values, 2, 1, (2, 4))
    np.testing.assert_allclose(result, 2*math.pi*(2+11), rtol=1e-14)
    np.testing.assert_allclose(model.wave_band_variance(edges, values[::-1], -2, 1, (2, 4)), result)


def tagged_orbit():
    plus, minus = [model.migration_crossing(p) for p in (1, -1)]
    np.testing.assert_allclose([plus["crossing_s"], plus["offset_m"]], [.666667, 911041],
                               rtol=1e-6)
    np.testing.assert_allclose(plus["crossing_s"], minus["crossing_s"], rtol=1e-13)
    np.testing.assert_allclose(plus["pitch"], -minus["pitch"], rtol=1e-13)
    assert 0.65 < plus["crossing_s"] < .68 and plus["log_p_ratio"] < 0


def moving_face():
    # Enumerate equal-volume parcels on the interval swept by relative
    # streaming; reversal and a face overtaking the beam give zero inflow.
    for duration in (5, 10, 20):
        for face in (0, 1e6):
            for speed in (-2e6, 2e6):
                offsets = (np.arange(100)+.5)*1e6
                crossed = np.count_nonzero(speed*duration-offsets >= face*duration)
                np.testing.assert_equal(model.incident_flux(1, 1e5, speed, face, duration),
                                        crossed*1e11)


    # The HT shock plane and ideal E=0 conditions are independent of a
    # flip of magnetic polarity. A grazing plane must refuse the mapping.
    flow = np.array([4e5, 2e4, 0.])
    field = np.array([.6, .8, 0.])
    normal = np.array([1., 0., 0.])
    vht, rel = model.ht_velocity(flow,field,normal,1e6)
    np.testing.assert_allclose(vht@normal,1e6)
    np.testing.assert_allclose(np.cross(vht-flow,field), 0., atol=1e-9)
    np.testing.assert_allclose(model.ht_velocity(flow,-field,normal,1e6)[1], -rel)
    with np.testing.assert_raises(ValueError):
        model.ht_velocity(flow,[0,1,0],normal,1e6)
    # Midpoint gyrophase quadrature of actual incident and returning rates,
    # including both signs of v_parallel on oblique and normal faces.
    phi = (np.arange(65536)+.5)*2*math.pi/65536
    for cosine in (-1.,-.6,0.,.8,1.):
        u = 2e6*cosine+1.5e6*math.sqrt(1-cosine*cosine)*np.cos(phi)-5e5
        exact = model.gyro_face_counts(1,1e5,2e6,1.5e6,cosine,5e5,20)
        expected = 2e6*np.array([np.maximum(u,0).mean(),np.maximum(-u,0).mean()])
        np.testing.assert_allclose(exact,expected,rtol=2e-8,atol=1e-6)

    # Small positive inflow survives when the moving face is one binary64
    # step below the maximum normal speed. For delta=1-v_face the exact
    # asymptote on this unit ring is (2 delta)^(3/2)/(3 pi).
    grazing = np.nextafter(1., 0.)
    incoming, outgoing = model.gyro_face_counts(1,1,0,1,0,grazing,1)
    np.testing.assert_allclose(incoming,(2*(1-grazing))**1.5/(3*math.pi),rtol=2e-14,atol=0)
    np.testing.assert_allclose(outgoing-incoming,grazing,rtol=2e-15)


def response():
    flux = np.array([[[1., 4.], [2., 5.]], [[np.nan]*2]*2, [[4., 8.], [1., 3.]]])
    aperture = np.array([[[0., 3.], [2., 0.]], [[np.nan]*2]*2, [[3., 0.], [0., 1.]]])
    np.testing.assert_equal(model.expected_counts(flux, aperture, [2., 0., 3.]), 77.)
    with np.testing.assert_raises(ValueError):
        model.expected_counts(flux, aperture, [2., 1., 3.])


if __name__ == "__main__":
    for test in (deck_and_keys, input_admission, shell_measure, decision_projection, joint_onset, pitch_exit, doppler, tagged_orbit, moving_face, response):
        test()
        print(f"PASS SolarOrbiter {test.__name__}", flush=True)

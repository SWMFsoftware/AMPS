"""Test conditional C35/45 sheath and ejecta hypotheses against LASCO total brightness."""

import argparse
from dataclasses import dataclass
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from scipy.optimize import nnls
from scipy.special import roots_legendre

from coronal_pb_profile import SIGMA_THOMSON_M2
from lasco_continuation import (
    CATALOG, SUPPORT_PA_DEG, catalog_times, detector_coordinates, read_image,
)
import lasco_rim_screen as rim
from prepare_coronal_inputs import verify_asset
from prepare_event import digest


DESIGN = Path(__file__).with_name("coronal_lasco_thomson_v1.json")
RSUN_M = rim.RSUN_M
REFERENCE_DENSITY_M3 = 1.e10
REFERENCE_RADIUS_RSUN = 10.
PA = np.arange(0.,360.,10.)


@lru_cache(maxsize=None)
def quadrature(order):
    q,w = roots_legendre(order)
    return (q+1.)/2.,w/2.


def disk_kernel(point, outgoing, limb):
    """Unpolarized Thomson power into the camera per electron per solar MSB.

    The electron position is in solar-radius units. The incident cone
    covers the finite solar disk. Integration over incident azimuth is
    analytic for the full (1+cos^2 chi) differential cross section.
    """
    radius = np.linalg.norm(point,axis=-1)
    a2 = radius**-2
    if np.any(a2 >= 1.) or not 0. <= limb <= 1.:
        raise ValueError("Thomson response requires an exterior ray and physical limb coefficient")
    c0 = np.sqrt(1.-a2)
    mu2 = np.sum(point*outgoing,axis=-1)**2*a2
    p = 1.5-.5*mu2
    q = 1.5*mu2-.5
    # Uniform cone moments are elementary. Use a cancellation-free form
    # for 1-c0 when the whole disk subtends a small angle.
    moment0 = a2/(1.+c0)
    moment2 = moment0*(1.+c0+c0*c0)/3.
    if limb:
        mu,w = quadrature(10)
        # Surface limb coordinate mu has c^2 = c0^2 + a^2 mu^2 for the
        # incident direction relative to the local radius. The Jacobian is
        # dc/dmu = a^2 mu/c. Include I(mu)/I_mean with I_mean/I0=1-u/3.
        c = np.sqrt(c0[...,None]**2+a2[...,None]*mu**2)
        moment0 = (1.-limb)*moment0+limb*a2*np.sum(w*mu**2/c,axis=-1)
        moment2 = (1.-limb)*moment2+limb*a2*np.sum(w*mu**2*c,axis=-1)
    return 3.*SIGMA_THOMSON_M2/8.*(p*moment0+q*moment2)/(1.-limb/3.)


def sphere_crossings(observer,rays,centre,radius):
    relative = centre-observer
    along = np.sum(rays*relative,axis=1)
    offset = relative-along[:,None]*rays
    square = radius**2-np.sum(offset**2,axis=1)
    delta = np.sqrt(np.maximum(square,0.))
    return along-delta,along+delta,square>0.


def cone_crossings(observer,rays,axis,cosine2):
    # Intersect the two-sided cone quadratic with the line. A later test
    # requires the positive axis side. Zero discriminants give no volume.
    l = np.sum(rays*axis,axis=1)
    h = np.dot(observer,axis)
    a = l*l-cosine2
    b = h*l-cosine2*np.sum(observer*rays,axis=1)  # half linear coefficient
    c = h*h-cosine2*np.dot(observer,observer)
    discriminant = b*b-a*c
    root = np.sqrt(np.maximum(discriminant,0.))
    q = -b-np.copysign(root,b)
    quadratic = (np.abs(a)>1.e-14)&(discriminant>0.)&(q!=0.)
    linear = (np.abs(a)<=1.e-14)&(b!=0.)
    s1 = np.divide(q,a,out=np.full_like(a,np.inf),where=quadratic)
    s2 = np.divide(c,q,out=np.full_like(a,np.inf),where=quadratic)
    s1[linear] = -c/(2.*b[linear])
    return s1,s2


def shell_ray(observer,rays,axis,width,inner,outer,limb,order):
    """Integrated excess tB/MSB and electron column/m² for one density layer.

    Surfaces are nested homothetic leading caps with the specified inner
    and outer apex in solar radii. Within the layer n_e = 10^10 m^-3 at
    10 solar radii times (r/10)^-2. A fitted scalar multiplies this density.
    This prescribes emissivity support, with no MHD compression model.
    """
    if not 0. < width < 90. or not 0. < inner < outer or np.linalg.norm(observer) <= outer:
        raise ValueError("invalid supported shell or observer location")
    sine = np.sin(np.deg2rad(width))
    ci,co = axis[None,:]*np.array([inner,outer])[:,None]/(1.+sine)
    # The centre vectors and radii use the same SSE scale. The observer
    # lies outside both spheres. Work on the finite positive camera ray.
    i0,i1,inside_inner = sphere_crossings(observer,rays,ci,inner*sine/(1.+sine))
    o0,o1,inside_outer = sphere_crossings(observer,rays,co,outer*sine/(1.+sine))
    # The cap is a radial graph. Close to the angular edge, points behind
    # its leading surface can lie sunward of the back of the outer
    # generating sphere. Enclose the full layer with a SUN-centred sphere.
    b0,b1,inside_bound = sphere_crossings(observer,rays,np.zeros(3),outer)
    brightness,column = np.zeros(len(rays)),np.zeros(len(rays))
    hit = inside_bound&(b1>np.maximum(b0,0.))
    if not np.any(hit):
        return brightness,column
    r = rays[hit]
    lo,hi = np.maximum(b0[hit],0.),b1[hit]
    bound = cone_crossings(observer,r,axis,1.-sine*sine)
    endpoints = np.column_stack((lo,hi,np.where(inside_inner[hit],i0[hit],hi),
                                 np.where(inside_inner[hit],i1[hit],hi),
                                 np.where(inside_outer[hit],o0[hit],hi),
                                 np.where(inside_outer[hit],o1[hit],hi),*bound))
    endpoints = np.sort(np.clip(endpoints,lo[:,None],hi[:,None]),axis=1)
    s0,s1 = endpoints[:,:-1],endpoints[:,1:]
    # On each open integration segment, the cap membership can change
    # only at a sphere or cone crossing. Check the leading radial root
    # at a midpoint. The rear sphere intersection has no cap support.
    midpoint = observer+(.5*(s0+s1))[...,None]*r[:,None,:]
    radius = np.linalg.norm(midpoint,axis=-1)
    mu = np.divide(midpoint@axis,radius,out=np.zeros_like(radius),where=radius>0.)
    fraction = (mu+np.sqrt(np.maximum(sine*sine-1.+mu*mu,0.)))/(1.+sine)
    apex = np.divide(radius,fraction,out=np.full_like(radius,np.inf),where=fraction>0.)
    accept = (s1>s0)&(mu>=np.sqrt(1.-sine*sine))&(apex>=inner)&(apex<=outer)
    row,seg = np.nonzero(accept)
    x,w = quadrature(order)
    ds = s1[row,seg]-s0[row,seg]
    nodes = s0[row,seg,None]+ds[:,None]*x
    pos = observer+nodes[...,None]*r[row,None,:]
    ne = REFERENCE_DENSITY_M3*(REFERENCE_RADIUS_RSUN/np.linalg.norm(pos,axis=-1))**2
    integral = ds[:,None]*RSUN_M*w*ne
    brightness[hit] = np.bincount(row,weights=np.sum(integral*disk_kernel(pos,-r[row,None,:],limb),axis=1),
                                  minlength=len(r))
    column[hit] = np.bincount(row,weights=integral.sum(axis=1),minlength=len(r))
    return brightness,column


@dataclass
class Frame:
    epoch: str
    observer_hci_m: np.ndarray
    rays: np.ndarray
    pixel_lookup: np.ndarray
    interpolation_weights: np.ndarray
    valid: np.ndarray
    brightness: np.ndarray

    def resample_native(self,pixels):
        # Zero weights contribute no pixel value. Validity is a separate
        # mask calculated from native calibration and annular coverage.
        return np.sum(pixels[self.pixel_lookup]*self.interpolation_weights,axis=-1)


def frame_rays(h,image,observer,radius,ray_offsets):
    # Use the same native WCS, bilinear weights and four-pixel aperture
    # for measured and forward-model brightness. The coarser requested
    # ray/radius grid is declared independently of measured residuals.
    angle = np.deg2rad(PA[:,None]+ray_offsets)
    rho = float(h["RSUN"])*radius
    row,col = detector_coordinates(h,-np.sin(angle[:,None,:])*rho[None,:,None],
                                  np.cos(angle[:,None,:])*rho[None,:,None])
    row0,col0 = np.floor(row).astype(int),np.floor(col).astype(int)
    fr,fc = row-row0,col-col0
    rows = row0[...,None]+np.array([0,0,1,1])
    cols = col0[...,None]+np.array([0,1,0,1])
    w = np.stack([(1.-fr)*(1.-fc),(1.-fr)*fc,fr*(1.-fc),fr*fc],axis=-1)
    inside = np.all((rows>=0)&(cols>=0)&(rows<image.shape[0])&(cols<image.shape[1]),axis=-1)
    annulus = ((PA+5.<SUPPORT_PA_DEG[0])|(PA-5.>SUPPORT_PA_DEG[1]))[:,None,None]
    fixed = np.clip(rows,0,image.shape[0]-1)*image.shape[1]+np.clip(cols,0,image.shape[1]-1)
    ids,mapping = np.unique(fixed,return_inverse=True)
    radiance = image.ravel()[ids]
    shape = mapping.reshape(rows.shape)
    valid = inside&annulus&np.all(np.isfinite(radiance[shape]),axis=-1)
    brightness = np.sum(np.nan_to_num(radiance)[shape]*w,axis=-1)
    if observer is None:
        # Quiet controls supply detector radiance only. There is no fake
        # spacecraft ephemeris or emitting event for these frames.
        return Frame(h["DATE-OBS"]+"Z",None,None,shape,w,valid,brightness)
    # The camera samples gnomonic TAN coordinates. Invert the known
    # detector rotation and map native offsets into the fixed HCI sky.
    cr1,cr2 = float(h["CRPIX1"])-1.,float(h["CRPIX2"])-1.
    c,colar = np.cos(np.deg2rad(float(h["CROTA2"]))),np.sin(np.deg2rad(float(h["CROTA2"])))
    dr,dc = ids//image.shape[1]-cr2,ids%image.shape[1]-cr1
    scale = rim.ARCSEC_TO_RAD*float(h["CDELT1"])
    west,north = scale*(c*dc-colar*dr),scale*(colar*dc+c*dr)
    axis = observer/np.linalg.norm(observer)
    n = np.array([0.,0.,1.])-axis[2]*axis
    n /= np.linalg.norm(n)
    rays = -axis+west[:,None]*np.cross(n,axis)+north[:,None]*n
    rays /= np.linalg.norm(rays,axis=1)[:,None]
    return Frame(h["DATE-OBS"]+"Z",observer,rays,shape,w,valid,brightness)


def paired_mean(a,b,mask):
    """Mean of simultaneous paired rays. A common 80% guard preserves gaps."""
    count = np.sum(mask,axis=-1)
    total = np.sum(np.where(mask,a-b,0.),axis=-1)
    return np.divide(total,count,out=np.full(mask.shape[:-1],np.nan),where=count>=.8*mask.shape[-1])


def fit_templates(observed,templates,training):
    """Nonnegative excess density with no fitted amplitudes on withheld rows."""
    use = training&np.isfinite(observed)&np.all(np.isfinite(templates),axis=-1)
    mat = templates[use]
    norm = np.linalg.norm(mat,axis=0)
    present = norm>0.
    if not np.any(present) or use.sum()<=int(present.sum()):
        raise ValueError("insufficient training support for the nonnegative brightness fit")
    coefficient = np.zeros(templates.shape[-1])
    value = nnls(mat[:,present]/norm[present],observed[use])[0]
    coefficient[present] = value/norm[present]
    return coefficient,templates@coefficient


def rms_score(y,p,keep):
    keep = keep&np.isfinite(y)&np.isfinite(p)
    if not np.any(keep):
        return {"samples":0,"rms_msb":None,"rms_observed_msb":None,"relative_rms":None}
    scale = np.sqrt(np.mean(y[keep]**2))
    error = np.sqrt(np.mean((y[keep]-p[keep])**2))
    return dict(samples=int(keep.sum()),rms_msb=float(error),rms_observed_msb=float(scale),
                relative_rms=float(error/scale) if scale>0. else None)


def layer_specs(case,fit,design):
    fitted = np.array(fit["apex_rsun"][1:])
    slow = np.r_[fitted,design["slow_later_apex_Rsun"]]
    fast = np.r_[fitted,design["fast_later_apex_Rsun"]]
    thin,broad = design["fractional_layer_thickness"]
    split = slow[2]/fast[2]
    inside = slow.copy()
    outside = fast.copy()
    if case == "slow_thin":
        return [("slow_brightness_layer",slow*(1.-thin),slow)]
    if case == "fast_thin":
        return [("fast_brightness_layer",fast*(1.-thin),fast)]
    if case == "fast_broad":
        return [("broad_outer_layer",fast*(1.-broad),fast)]
    # Either optical identity at the original pair of fitted C3 knots is
    # possible. Extend the early fractional separation from the FIRST
    # follow-up as a declared unmeasured sensitivity for the other curve.
    if case.endswith("anchor_outer"):
        inside[:2] *= split
    elif case.endswith("anchor_inner"):
        outside[:2] /= split
    else:
        raise ValueError(f"unknown optical hypothesis {case}")
    lower = inside if case.startswith("filled") else outside*(1.-thin)
    if np.any(lower<inside):
        raise ValueError("brightness layers overlap")
    return [("inner_brightness_layer",inside*(1.-thin),inside),("outer_excess",lower,outside)]


def simulate(frames,spec,axis,width,limb,order,cache):
    result = []
    for i,f in enumerate(frames):
        columns = []
        for _,lower,upper in spec:
            key = (f.epoch,float(lower[i]),float(upper[i]),limb,order)
            if key not in cache:
                native,_ = shell_ray(f.observer_hci_m/RSUN_M,f.rays,axis,width,lower[i],upper[i],limb,order)
                cache[key] = f.resample_native(native)
            columns.append(cache[key])
        result.append(np.stack(columns,axis=-1))
    return np.asarray(result)


def compare_hypothesis(native,observed,quiet,masks,fit_pa,exposure):
    """Compare fixed and consecutive differences on the measured aperture."""
    fixed_mask,running_mask,quiet_mask = masks
    fixed = np.stack([paired_mean(native[...,k],0.,fixed_mask)
                      for k in range(native.shape[-1])],axis=-1)
    running = np.stack([paired_mean(native[1:,...,k],native[:-1,...,k],running_mask)
                        for k in range(native.shape[-1])],axis=-1)
    train = np.broadcast_to(fit_pa[None,:,None],observed.shape).copy()
    # The full final image is withheld from brightness fitting. Its
    # geometry has been chosen in the optical edge screen, so the test
    # measures brightness transfer conditional on those known positions.
    train[-1] = False
    coefficient,predicted = fit_templates(observed,fixed,train)
    pred_run = running@coefficient
    quiet_template = np.stack([paired_mean(native[2,...,k],0.,quiet_mask)
                               for k in range(native.shape[-1])],axis=-1)
    q_coeff,q_pred = fit_templates(quiet,quiet_template,np.broadcast_to(fit_pa[:,None],quiet.shape))
    per_frame,result = [],[]
    for i in range(len(exposure)):
        all_pa = np.ones_like(observed[i],dtype=bool)
        c,p = fit_templates(observed[i],fixed[i],train[0])
        per_frame.append(c)
        result.append(dict(reception_utc=exposure[i],
                       fixed_all=rms_score(observed[i],predicted[i],all_pa),
                       fixed_withheld_pa=rms_score(observed[i],predicted[i],~train[0]),
                       per_frame_density_at_10R_m3=(REFERENCE_DENSITY_M3*c).tolist(),
                       per_frame_withheld_pa=rms_score(observed[i],p,~train[0])))
    metrics = dict(shared_density_at_10R_m3=(REFERENCE_DENSITY_M3*coefficient).tolist(),
                   fixed_training=rms_score(observed,predicted,train),
                   fixed_last_epoch=rms_score(observed[-1],predicted[-1],all_pa),
                   quiet_withheld_pa=rms_score(quiet,q_pred,~train[0]),
                   quiet_density_at_10R_m3=(REFERENCE_DENSITY_M3*q_coeff).tolist(),
                   epochs=result)
    return metrics,predicted,pred_run


def run(packet,fit_file,soho_file,full_file,output):
    design=json.loads(DESIGN.read_text())
    if digest(full_file)!=design["full_circle_sha256"]:
        raise ValueError("full-circle optical receipt differs from pinned input")
    optical=json.loads(full_file.read_text())
    if digest(fit_file)!=optical["fit_sha256"] or digest(soho_file)!=optical["soho_sha256"]:
        raise ValueError("ephemeris or original fitted geometry changed")
    fit=json.loads(fit_file.read_text())
    cap=next(h for h in fit["fits"] if h["case"]==design["geometry"])
    pa_training=(PA//30)%3!=2
    files=set(design["event_frames"]+design["quiet_frames"]+[CATALOG])
    for name in files:
        verify_asset(packet/name,optical["files"][name])
    catalog=catalog_times(packet/CATALOG)
    soho=rim.read_soho(soho_file)
    rotation=np.asarray(fit["rotation_hci_from_icrf"])
    radius=np.arange(4.5,26.,design["radial_stride_native_pixels"]*optical["radial_sample_rsun"])
    offsets=np.linspace(-5.,5.,design["rays_per_sector"])
    frames=[]
    for name in design["event_frames"]:
        header,image=read_image(packet/name,catalog[name])
        observer,_=rim.exposure_geometry(header["DATE-OBS"]+"Z",soho,rotation)
        frames.append(frame_rays(header,image,observer,radius,offsets))
    q0,q1,q2,q3=[frame_rays(*read_image(packet/name,catalog[name]),None,radius,offsets)
                 for name in design["quiet_frames"]]
    brightness=np.stack([frame.brightness for frame in frames])
    mask=np.stack([frame.valid for frame in frames])
    fixed_mask=mask&q3.valid
    running_mask=mask[1:]&mask[:-1]
    quiet_mask=q3.valid&q1.valid
    observed=paired_mean(brightness,q3.brightness,fixed_mask)
    observed_running=paired_mean(brightness[1:],brightness[:-1],running_mask)
    quiet=paired_mean(q3.brightness,q1.brightness,quiet_mask)
    quiet_running=paired_mean(q3.brightness,q2.brightness,q3.valid&q2.valid)
    quiet_floor=paired_mean(q1.brightness,q0.brightness,q1.valid&q0.valid)
    cases,products=[],{}
    cache={}
    axis,width=np.asarray(cap["direction_hci"]),cap["width_deg"]
    epochs=[f.epoch for f in frames]
    limb,order=design["limb_darkening"],design["los_order"]
    last=np.ones_like(observed_running[-1],dtype=bool)
    scenarios={k:layer_specs(k,cap,design) for k in design["hypotheses"]}
    # Translate both radial bounds by the same physical apex displacement.
    # This repeats the fit without retuning the thickness or the detector.
    base=scenarios["filled_anchor_inner"]
    for shift in design["displaced_apex_Rsun"]:
        scenarios[f"filled_displaced_{shift:+g}"]=[(name,a+shift,b+shift) for name,a,b in base]
    for name,spec in scenarios.items():
        native=simulate(frames,spec,axis,width,limb,order,cache)
        metrics,fixed,running=compare_hypothesis(native,observed,quiet,
                              (fixed_mask,running_mask,quiet_mask),pa_training,epochs)
        metrics["running_withheld_epoch"]=rms_score(observed_running[-1],running[-1],last)
        metrics["running_withheld_pa"]=rms_score(observed_running,running,
                                                     np.broadcast_to(~pa_training[None,:,None],running.shape))
        metrics["hypothesis"]=name
        metrics["layers"]=[dict(name=n,inner_apex_Rsun=a.tolist(),outer_apex_Rsun=b.tolist())
                           for n,a,b in spec]
        cases.append(metrics)
        products[f"{name}_fixed_msb"]=fixed
        products[f"{name}_running_msb"]=running
    # Enclose the LOS numerical effect separately from unknown solar noise.
    # Use the exact same fit data, ray geometry and velocity interpretation.
    refinement={}
    for name,spec in {"filled_anchor_inner":base}.items():
        refined=simulate(frames,spec,axis,width,limb,2*order,cache)
        m,tb,_=compare_hypothesis(refined,observed,quiet,(fixed_mask,running_mask,quiet_mask),
                                  pa_training,epochs)
        nominal=products[f"{name}_fixed_msb"]
        refinement[name]=dict(last_fixed=m["fixed_last_epoch"],
            fit_prediction_rms_delta=rms_score(nominal,tb,np.ones_like(tb,dtype=bool)))
    output.mkdir(parents=True,exist_ok=False)
    product=output/"thomson-profiles.npz"
    np.savez_compressed(product,observed_fixed_msb=observed,observed_running_msb=observed_running,
       quiet_fixed_msb=quiet,quiet_running_msb=quiet_running,quiet_floor_msb=quiet_floor,
       radius_Rsun=radius,pa_deg=PA,training_pa=pa_training,**products)
    report=dict(schema="bastille-c3-thomson-geometry-screen-v1",physical_admission="SKIP",
                scope="conditional optical geometry, amplitude fit on common native ray means",
                inputs=design,design_sha256=digest(DESIGN),script_sha256=digest(Path(__file__)),
                full_circle_sha256=digest(full_file),fit_sha256=digest(fit_file),soho_sha256=digest(soho_file),
                file_sha256={name:optical["files"][name]["sha256"] for name in sorted(files)},
                reception_utc=epochs,training_pa_deg=PA[pa_training].tolist(),
                withheld_pa_deg=PA[~pa_training].tolist(),cases=cases,los_refinement=refinement,
                profiles_sha256=digest(product))
    (output/"thomson-receipt.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet",type=Path,required=True)
    parser.add_argument("--fits",type=Path,required=True)
    parser.add_argument("--soho",type=Path,required=True)
    parser.add_argument("--full-circle",type=Path,required=True)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    run(args.packet,args.fits,args.soho,args.full_circle,args.output)


if __name__=="__main__":
    main()

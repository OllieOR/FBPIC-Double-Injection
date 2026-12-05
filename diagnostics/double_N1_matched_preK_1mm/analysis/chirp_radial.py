"""Additive chirp and archived double-injection radial-gap analysis.
Original leading-window metrics remain unchanged.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from . import reader
from .core import measurements,particles
from .core.bunch import MIN_EFFECTIVE_COUNT
NEAR_AXIS_UM = 2.0
RADIAL_BIN_UM = 0.25
MIN_GAP_UM = 1.0
MIN_INNER_FRACTION = 0.05
ORIGINS = ("N1", "N2", "N_total")


def low_charge_radial_gap(radius, charge, max_gap_charge):
    """Find the first weakly occupied 1 µm interval before any outer charge."""
    weights = charge[radius <= NEAR_AXIS_UM]
    if not np.any(weights > 0) or weights.sum() ** 2 < MIN_EFFECTIVE_COUNT * (weights @ weights):
        return None
    bins = np.floor(radius / RADIAL_BIN_UM).astype(int)
    charge_by_bin = np.bincount(bins, weights=charge)
    cumulative = np.r_[0., charge_by_bin.cumsum()]
    width = round(MIN_GAP_UM / RADIAL_BIN_UM)
    starts = np.arange(round(NEAR_AXIS_UM / RADIAL_BIN_UM), len(cumulative) - width)
    ends = starts + width
    inside = cumulative[starts]
    gap_charge = cumulative[ends] - inside
    last_occupied = np.flatnonzero(charge_by_bin > 0)[-1]
    min_inner = MIN_INNER_FRACTION * cumulative[-1]
    valid = np.flatnonzero((gap_charge <= max_gap_charge)
                           & (inside >= min_inner) & (ends <= last_occupied))
    if valid.size:
        i = valid[0]
        return float(starts[i] * RADIAL_BIN_UM), float(ends[i] * RADIAL_BIN_UM)
    return None


def beam_metrics(data, mask, radius, resolved):
    values = measurements.statistics(data, mask)
    charge = values["charge_pC"]
    compact_charge = float(data["q"][mask & (radius <= NEAR_AXIS_UM)].sum())
    values["compact_charge_pC"] = compact_charge
    values["compact_fraction"] = compact_charge / charge if charge > 0 else np.nan
    emittance = np.sqrt(
        values["normalised_emittance_x_mm_mrad"] * values["normalised_emittance_y_mm_mrad"]
    )
    mean = values["mean_K_MeV"]
    spread = values["rms_spread_MeV"]
    terms = np.asarray([charge, mean, spread, emittance])
    merit = charge * mean / (spread * emittance) if np.all(np.isfinite(terms) & (terms > 0)) else np.nan
    values["geometric_mean_normalised_emittance_mm_mrad"] = emittance
    values["F_improved_pC_per_mm_mrad"] = merit
    values["F_energy_weighted_pC_MeV_per_mm_mrad"] = merit * mean
    return values if resolved else dict.fromkeys(values, np.nan)


def measure(run, frame, by_origin, minimum_energy, percentages, keep_panel):
    combined = reader.combine(by_origin["N1"], by_origin["N2"])
    frame.bunch = particles.detect_bunch(combined, frame)
    resolved = frame.bunch.resolved
    uncut = reader.selected(combined, frame, threshold=minimum_energy)
    split = int(uncut[:len(by_origin["N1"]["q"])].sum())
    energetic = {key: values[uncut] for key, values in combined.items() if key != "id"}
    radius = np.hypot(energetic["x"], energetic["y"])
    charge = energetic["q"]
    full_charge = float(charge.sum())
    base = dict(
        case=run.label, iteration=frame.iteration,
        distance_from_entrance_um=frame.laser_um - run.entrance_um,
        selection=f"xi_window_K{minimum_energy:g}" if resolved else "unresolved_xi",
        longitudinal_status=frame.bunch.status, minimum_K_MeV=minimum_energy,
        xi_rear_um=frame.bunch.low, xi_front_um=frame.bunch.high,
    )
    rows, gaps, limits = [], [], {}
    parts = {"N1": slice(0, split), "N2": slice(split, None), "N_total": slice(None)}
    data_by_origin = {
        origin: {key: values[part] for key, values in energetic.items()}
        for origin, part in parts.items()
    }
    all_energetic = np.ones(len(radius), dtype=bool)
    before = {
        origin: beam_metrics(data_by_origin[origin], all_energetic[part], radius[part], resolved)
        for origin, part in parts.items()
    }
    for percent in percentages:
        allowed = full_charge * percent / 100
        gap = low_charge_radial_gap(radius, charge, allowed) if resolved else None
        low, high = gap or (np.nan, np.nan)
        limit = (low + high) / 2
        limits[percent] = limit
        filtered = radius <= limit if gap else all_energetic
        status = "applied" if gap else ("no radial gap" if resolved else "unresolved longitudinal window")
        note = dict(
            **base, max_gap_charge_percent=percent, radial_status=status,
            radial_gap_low_um=low, radial_gap_high_um=high, radial_cut_um=limit,
            max_gap_charge_pC=allowed if resolved else np.nan,
            gap_charge_pC=float(charge[(radius >= low) & (radius < high)].sum()) if gap else np.nan,
            min_inner_charge_percent=100 * MIN_INNER_FRACTION,
        )
        gaps.append(note)
        for origin, part in parts.items():
            data = data_by_origin[origin]
            previous = before[origin]
            after = beam_metrics(data, filtered[part], radius[part], resolved) if gap else previous
            before_charge = previous["charge_pC"]
            rows.append(dict(
                **note, origin=origin,
                retained_charge_fraction=after["charge_pC"] / before_charge if before_charge > 0 else np.nan,
                **{f"before_{key}": value for key, value in previous.items()}, **after,
            ))
    panel = None
    if keep_panel:
        panel = dict(
            case=run.label, distance=base["distance_from_entrance_um"], resolved=resolved,
            radius=radius, q=charge, K=energetic["K"],
            xi=energetic["z"] - frame.laser_um, uz=energetic["uz"],
            is_n1=np.arange(len(radius)) < split, limits=limits,
        )
    return rows, gaps, panel



def chirp(p,m,frame):
    """Charge-weighted least squares in xi (head is increasing xi)."""
    q=p['q'][m];x=p['z'][m]-frame.laser_um;k=p['K'][m];u=p['uz'][m]
    keys=('sigma_xi_um','mean_xi_um','chirp_K_MeV_per_um','chirp_uz_per_um','curvature_K_MeV_per_um2','linear_residual_rms_MeV','quadratic_residual_rms_MeV','correlated_rms_MeV','energy_correlation','mean_axis_Ez_GVm','axis_Ez_slope_GVm_per_um')
    out=dict.fromkeys(keys,np.nan)
    if len(q)<3 or q.sum()<=0 or q.sum()**2/(q@q)<MIN_EFFECTIVE_COUNT:return out
    q=q/q.sum();xc=float(q@x);d=x-xc;sigma=float(np.sqrt(q@(d*d)))
    out.update(sigma_xi_um=sigma,mean_xi_um=xc)
    if sigma<=1e-12:return out
    t=d/sigma;km=q@k;um=q@u;sk=np.sqrt(q@((k-km)**2));slope=(q@(t*(k-km)))/sigma
    fitted=km+slope*d;res=np.sqrt(q@((k-fitted)**2))
    out.update(chirp_K_MeV_per_um=slope,chirp_uz_per_um=(q@(t*(u-um)))/sigma,
               linear_residual_rms_MeV=res,correlated_rms_MeV=abs(slope)*sigma,
               energy_correlation=slope*sigma/sk if sk>0 else np.nan)
    A=np.column_stack([np.ones(len(t)),t,t*t]);coef,_,rank,_=np.linalg.lstsq(A*np.sqrt(q[:,None]),(k-km)*np.sqrt(q),rcond=None)
    if rank==3:
        out.update(curvature_K_MeV_per_um2=2*coef[2]/sigma**2,quadratic_residual_rms_MeV=np.sqrt(q@((k-km-A@coef)**2)))
    E=np.interp(x,frame.xi,frame.ez_axis);emean=q@E
    out.update(mean_axis_Ez_GVm=emean,axis_Ez_slope_GVm_per_um=(q@(t*(E-emean)))/sigma)
    return out


def extra_snapshot(run,frame,pops):
    # Identical shared gap of the archived double-injection 0.1% sweep.
    rows,gaps,_=measure(run,frame,pops,20.,[.1],False)
    gap=gaps[0];cut=gap['radial_cut_um'];result=[]
    for o in ('N1','N2','N_total'):
        p=pops[o];m=reader.selected(p,frame,threshold=20.)
        for tag in ('longitudinal','radial_0p1pct'):
            use=m if tag=='longitudinal' or not np.isfinite(cut) else m&(np.hypot(p['x'],p['y'])<=cut)
            val=beam_metrics(p,use,np.hypot(p['x'],p['y']),frame.bunch.resolved)
            result.append(dict(case=run.label,origin=o,iteration=frame.iteration,distance_from_entrance_um=frame.laser_um-run.entrance_um,
                               selection=tag,radial_status=gap['radial_status'],radial_cut_um=cut,**val,**chirp(p,use,frame)))
    return result,rows,gaps


def render_extra(runs,dest):
    from .compare_figures import cases,STYLE,shade,save
    import matplotlib.pyplot as plt
    dest=Path(dest);dest.mkdir(parents=True,exist_ok=True)
    t=pd.DataFrame([x for r in runs for x in r.extra_rows]);g=pd.DataFrame([x for r in runs for x in r.radial_gaps]);b=pd.DataFrame([x for r in runs for x in r.radial_rows])
    t.to_csv(dest/'chirp_and_beam_metrics.csv',index=False);g.to_csv(dest/'radial_gap_history.csv',index=False);b.to_csv(dest/'radial_before_after.csv',index=False)
    t[t.iteration.eq(19950)].to_csv(dest/'final_chirp_and_beam_metrics.csv',index=False)
    b[b.iteration.eq(19950)].to_csv(dest/'final_radial_cut_summary.csv',index=False)
    specs=[('01_Chirp','chirp_K_MeV_per_um','dK/dξ (MeV/µm)'),('02_Momentum_chirp','chirp_uz_per_um','duz/dξ (µm⁻¹)'),('03_Curvature','curvature_K_MeV_per_um2','d²K/dξ² (MeV/µm²)'),('04_Residual_spread','linear_residual_rms_MeV','Linear residual RMS (MeV)'),('05_Quadratic_residual','quadratic_residual_rms_MeV','Quadratic residual RMS (MeV)'),('06_Bunch_length','sigma_xi_um','RMS bunch length (µm)'),('07_Field_gradient','axis_Ez_slope_GVm_per_um','On-axis Ez slope (GV/m/µm)'),('08_Figure_of_merit','F_energy_weighted_pC_MeV_per_mm_mrad','Q mean K / (relative spread εgeom)'),('09_Charge','charge_pC','Charge (pC)'),('10_Relative_spread','relative_rms_spread','Relative RMS spread (fraction)')]
    for name,col,y in specs:
        fig,axs=plt.subplots(2,2,figsize=(12,7.5),sharex=True,sharey=True,layout='constrained')
        for i,tag in enumerate(('longitudinal','radial_0p1pct')):
            for j,o in enumerate(('N1','N2')):
                ax=axs[i,j]
                for label,r,origin in cases(runs):
                    if origin!=o:continue
                    v=t[t.case.eq(r.label)&t.origin.eq(o)&t.selection.eq(tag)]
                    ax.plot(v.distance_from_entrance_um,v[col],color=STYLE[label][0],ls=STYLE[label][1],label=label,lw=1.5)
                shade(ax);ax.set_title(f'{o} · {tag}');ax.set_ylabel(y);ax.legend(frameon=False,fontsize=8)
                if 'chirp' in col or 'curvature' in col or 'slope' in col:ax.axhline(0,color='.6',lw=.7)
                if i==1:ax.set_xlabel('Laser propagation (µm)')
        save(fig,dest/(name+'.png'))
    fig,ax=plt.subplots(figsize=(10,4.8),layout='constrained')
    for r in runs:
        v=g[g.case.eq(r.label)];ax.plot(v.distance_from_entrance_um,v.radial_cut_um,color=STYLE[r.short+' N1'][0],label=r.label)
    shade(ax);ax.set(xlabel='Laser propagation (µm)',ylabel='Adaptive radial boundary (µm)',title='0.1% shared radial gap · absent gap = no radial cut');ax.legend(frameon=False);save(fig,dest/'11_Radial_boundary.png')

    # Compare the three simulated points directly, rather than extrapolating a
    # concentration optimum. Both selections remain available in the table.
    final=t[t.iteration.eq(19950)&t.origin.isin(('N1','N2'))].copy()
    densities={r.label:r.config['n_N']/1e24 for r in runs}
    final['N1_nuclei_density_1e24_m3']=final.case.map(densities)
    final=final.sort_values(['selection','origin','N1_nuclei_density_1e24_m3'])
    final.to_csv(dest/'final_N1_density_scan.csv',index=False)
    fig,axs=plt.subplots(2,2,figsize=(10,7.4),sharex=True,layout='constrained')
    for ax,(col,y,scale) in zip(axs.flat,[
            ('chirp_K_MeV_per_um','dK/dξ (MeV/µm)',1),
            ('charge_pC','Charge (pC)',1),
            ('relative_rms_spread','Relative RMS spread (%)',100),
            ('F_energy_weighted_pC_MeV_per_mm_mrad','Figure of merit',1)]):
        for origin,color,marker in [('N1','#28688c','o'),('N2','#197c73','s')]:
            v=final[final.selection.eq('radial_0p1pct')&final.origin.eq(origin)]
            ax.plot(v.N1_nuclei_density_1e24_m3,v[col]*scale,linestyle='none',marker=marker,
                    color=color,label=origin,markersize=6)
        ax.set_ylabel(y);ax.grid(axis='y',alpha=.17)
        if 'chirp' in col:ax.axhline(0,color='.6',lw=.7)
        ax.set_xticks(sorted(densities.values()),[f'{n:.3f}' for n in sorted(densities.values())])
    axs[0,0].legend(frameon=False)
    for ax in axs[-1,:]:ax.set_xlabel('N1 nuclei density (10²⁴ m⁻³)')
    fig.suptitle('Final bunch properties · matched pre-K · iteration 19950')
    save(fig,dest/'12_Final_N1_density_scan.png')

#!/usr/bin/env python3
"""20% vs Mid-N1 matched vs 5% matched: complete 1-mm leading-bunch comparison."""
from pathlib import Path
from tempfile import TemporaryDirectory
from datetime import datetime,timezone
import argparse,json,sys
import numpy as np
import pandas as pd
from .joined import ExtendedRun
from .matched import MatchedRun, LOW_N, MID_N, HIGH_N
from .chirp_radial import render_extra
from .compare_figures import (curves,laser,wake,spectra_phase,selection_audit,fband,field_charge,
                              injection,frozen_separatrices,fixed_id,overlap)

PROJECT=Path(__file__).resolve().parents[3]
SHARED=("Nz","Nr","Nm","dt","zmin","zmax","rmax","p_rmax","p_zmin","p_zmax",
        "p_nz","p_nr","p_nt","a0","w0","tau","z0","z_foc","lambda0","theta_pol",
        "v_window","window_travel","N_step","diag_period","history_period","last_snapshot",
        "nitrogen_full_end","nitrogen_taper_length","n_N_second","random_seed")

def verify_three(old,mid,low):
    # The high-density case is the original joined 20% simulation.
    runs=(old,mid,low)
    expected_fields=set(range(0,20000,50))
    expected_history=set(range(0,20000,200))|{19950}
    for r,n in zip(runs,(HIGH_N,MID_N,LOW_N)):
        cfg=r.config
        if set(r.index)!=expected_fields or set(r.history_index)!=expected_history:
            raise ValueError(f'{r.label}: expected 400 fields and 101 histories')
        if not np.isclose(cfg['n_N'],n,rtol=1e-12,atol=0):
            raise ValueError(f'{r.label}: unexpected N1 density')
        if not np.isclose(2*cfg['n_He']+5*cfg['n_N'],9e24,rtol=1e-12,atol=0):
            raise ValueError(f'{r.label}: pre-K plateau mismatch')
    for r in (mid,low):
        for key in SHARED + ('ramp_length','second_start','second_ramp','second_plateau','second_end','second_density_compensation','n_order','boundaries','helium_level_start','nitrogen_level_start','n_He_accelerator','use_cuda','checkpoint_period'):
            if key not in old.config or key not in r.config or old.config[key]!=r.config[key]:
                raise ValueError(f'{r.label} differs from 20% in {key}')
        if r.original_config!=old.manifest['original_parameters'] or r.reference_fingerprint!=old.manifest['original_fingerprint']:
            raise ValueError(f'{r.label}: archived reference differs from actual 20% run')
    if not np.isclose(mid.config['n_N'],(low.config['n_N']+old.config['n_N'])/2,rtol=1e-12,atol=0):
        raise ValueError('Mid-N1 must be the exact nuclei-density midpoint')
    if len({old.original,old.path,mid.path,low.path})!=4:
        raise ValueError('Run inputs must be distinct')
    # Evaluate the executed density functions, not just the plateau values.
    import importlib.util
    z=np.linspace(0,1.2e-3,4801)
    profiles=[]
    for r in runs:
        path=(getattr(r,'original',None) or r.path)/'run_input.py'
        spec=importlib.util.spec_from_file_location('density_'+str(len(profiles)),path)
        mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
        record=json.loads((path.parent/'run_config.json').read_text())
        if mod.parameters()!=record['parameters'] or mod.code_fingerprint()!=record.get('input_fingerprint'):
            raise ValueError(f'{r.label}: executed source mismatch')
        profile=np.asarray(mod.density_columns(z))
        if profile.shape!=(len(z),7) or not np.isfinite(profile).all():
            raise ValueError(f'{r.label}: invalid density profile')
        profiles.append(profile)
    high,middle,lower=profiles
    for r,profile in zip((mid,low),(middle,lower)):
        for col in (3,5): # N2 and pre-K density
            if not np.allclose(profile[:,col]/1e24,high[:,col]/1e24,rtol=1e-11,atol=1e-12):
                raise ValueError(f'{r.label}: prescribed N2 or pre-K profile mismatch')
    if not np.allclose(middle[:,2]/1e24,(high[:,2]+lower[:,2])/2e24,rtol=1e-11,atol=1e-12):
        raise ValueError('Mid-N1 longitudinal profile is not the exact midpoint')
    return True


def protect_output(out, inputs):
    out=out.resolve()
    for source in inputs:
        src=source.resolve()
        if out==src or out in src.parents or src in out.parents:
            raise ValueError(f'Unsafe result location {out} / {src}')

def run(a):
    project=a.project.expanduser().resolve()
    paths={
        'original20':(a.original20 or project/'runs/second_injection_175_205um_run').expanduser().resolve(),
        'extension20':(a.extension20 or project/'runs/second_injection_175_205um_1mm_extension').expanduser().resolve(),
        'mid':(a.mid or project/'runs/double_injection_MidN1_matched_preK_1mm_run').expanduser().resolve(),
        'matched5':(a.matched5 or project/'runs/double_injection_N1_5pct_matched_preK_1mm_run').expanduser().resolve(),
    }
    dest=(a.output_root or project/'results/comparisons/double_N1_matched_preK_1mm').expanduser().resolve()
    protect_output(dest,paths.values())
    old=ExtendedRun(paths['original20'],paths['extension20'],a.scan_step)
    mid=MatchedRun(paths['mid'],a.scan_step,mid=True)
    matched=MatchedRun(paths['matched5'],a.scan_step)
    old.short='20%';old.label='20% N1 · original'
    runs=(old,mid,matched);verify_three(*runs)
    print('\nDOUBLE N1 20% vs Mid-N1 matched vs 5% matched · COMPLETE 1 mm LEADING-BUNCH COMPARISON')
    for r in runs:
        print(f'  {r.label}: {r.path} | fields {len(r.index)}, histories {len(r.history_index)}, final {r.latest}',flush=True)
    print('  Output:',dest,flush=True)
    if a.dry_run:
        print('DRY RUN PASSED: all three completed inputs verified; no files written.')
        return 0
    dest.mkdir(parents=True,exist_ok=True)
    folder=a.mode+'_'+datetime.now(timezone.utc).strftime('%Y%m%d_%H%M%S')
    target=dest/folder
    if target.exists():raise ValueError(f'Result folder already exists: {target}')
    with TemporaryDirectory(prefix='.rendering-',dir=dest) as tmp:
        out=Path(tmp)/folder;out.mkdir()
        if a.mode=='overlap':
            overlap(runs,out/'00_Run_validation')
        else:
            if a.mode=='selection-check':
                stages={0,2000,6000,10750,14000,18000,19950}
                for r in runs:r.chosen=[it for it in r.chosen if it in stages]
            for r in runs:
                print('Scanning',r.label,flush=True)
                r.scan(collect_context=a.mode in ('full','context'))
            if a.mode in ('full','selection-check'):
                selection_audit(runs,out/'03_electrons'/'01_Leading_selection')
                render_extra(runs,out/'10_Chirp_and_radial')
                spectra_phase(runs,out/'10_Chirp_and_radial'/'radial_spectra_and_phase',radial=True)
            if a.mode in ('full','context'):
                wake(runs,out/'01_wake')
                laser(runs,out/'02_laser')
                injection(runs,out/'04_injection',with_history=not a.skip_history,with_cohort=not a.skip_cohort)
                if not a.skip_separatrix:frozen_separatrices(runs,out/'05_separatrix')
            if a.mode=='full':
                curves(runs,out/'03_electrons'/'02_Leading_evolution')
                spectra_phase(runs,out/'03_electrons'/'03_Spectra_and_phase')
                fband(runs,out/'06_F_band')
                field_charge(runs,out/'07_Field_and_charge')
                if not a.skip_tracking:fixed_id(runs,out/'08_peak_electron',sample_step=a.tracking_step)
            if a.mode in ('full','context'):
                overlap(runs,out/'00_Run_validation')
            if a.mode=='full':
                source=out/'09_Source_data';source.mkdir()
                for filename,table in [
                    ('leading_beam_all_cuts.csv',pd.concat([r.beam for r in runs],ignore_index=True)),
                    ('leading_band_metrics.csv',pd.concat([r.band for r in runs],ignore_index=True)),
                    ('leading_boundary_history.csv',pd.concat([r.snapshots for r in runs],ignore_index=True)),
                    ('leading_cut_sensitivity.csv',pd.concat([r.sensitivity for r in runs],ignore_index=True))]:
                    table.to_csv(source/filename,index=False)
        (out/'source.json').write_text(json.dumps(dict(
            package='double_N1_matched_preK_1mm_v1',
            created_utc=datetime.now(timezone.utc).isoformat(),mode=a.mode,
            cases=[f'{r.short} {origin}' for r in runs for origin in ('N1','N2')],
            selection='independent per-run leading charge gap from combined near-axis K>=20 MeV N1+N2',
            beam_metrics='shared within-run longitudinal interval, all radii, forward u_z>=1, K>=20 MeV',
            physics='all three match prescribed pre-K density and N2; Mid-N1 is the exact N1 nuclei-density midpoint',
            caution='different initial plasma composition; not a pure beam-loading isolation',
            sources={k:str(v) for k,v in paths.items()},run_metadata=[r.source() for r in runs]),indent=2,default=str))
        (out/'START_HERE.md').write_text("""# N1 20% vs Mid-N1 matched vs 5% matched, complete leading-bunch comparison

All three use the same prescribed pre-K density profile, numerical resolution, laser and N2 source. Mid-N1 is the exact midpoint of the N1 nuclei densities, not an exact 12.5% molecular fraction. Initial free and fully stripped densities differ. This is not proof of isolated bunch coupling.

0. `00_Run_validation`: original 20% checkpoint overlap; both fresh matched inputs verified.
1. `01_wake`: shared scales, three-run density and field maps.
2. `02_laser`: laser spot size, peak a_E and optical energy.
3. `03_electrons`: six traces (20%, Mid-N1 matched and 5% matched N1/N2), independently detected leading intervals, spectra, full phase-space and charge-gap overlays.
4. `04_injection`: exact archived density profiles, first-recorded histories, iteration-6000 cohort.
5. `05_separatrix`: separate wake-physics context, not used to choose electron populations.
6. `06_F_band`: same particle-level 20-MeV-band metrics.
7. `07_Field_and_charge`: side-by-side total and separate N1/N2 for each run.
8. `08_peak_electron`: fixed species-local IDs and gathered fields.
9. `09_Source_data`: underlying comparative CSVs.
10. `10_Chirp_and_radial`: additive chirp, residual spread, curvature, shared 0.1% radial gap, beam metrics and FOM; original selection unchanged. Final metrics versus the actual N1 nuclei density are also saved.

All runs use a common K≥20 MeV forward-electron threshold and independently detect the leading interval in each run using the combined near-axis energetic nitrogen charge distribution. The reported beam properties integrate all radii within that interval. Initial results should be inspected with `--mode selection-check` to ensure the gap selects the intended peak in each case.
""")
        out.rename(target)
    print('COMPARISON COMPLETE:',target,flush=True)
    return 0

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project',type=Path,default=PROJECT)
    p.add_argument('--original20',type=Path)
    p.add_argument('--extension20',type=Path)
    p.add_argument('--mid',type=Path)
    p.add_argument('--matched5',type=Path)
    p.add_argument('--output-root',type=Path)
    p.add_argument('--mode',choices=('full','selection-check','context','overlap'),default='full')
    p.add_argument('--scan-step',type=int,default=50)
    p.add_argument('--tracking-step',type=int,default=200)
    p.add_argument('--skip-history',action='store_true')
    p.add_argument('--skip-cohort',action='store_true')
    p.add_argument('--skip-separatrix',action='store_true')
    p.add_argument('--skip-tracking',action='store_true')
    p.add_argument('--dry-run',action='store_true')
    p.add_argument('--self-test',action='store_true')
    a=p.parse_args(argv)
    if a.self_test:
        from .compare_tests import run_tests
        run_tests();return 0
    return run(a)

if __name__=='__main__':
    try:sys.exit(main())
    except (ValueError,KeyError,RuntimeError,OSError) as error:sys.exit(f'Comparison stopped safely: {error}')

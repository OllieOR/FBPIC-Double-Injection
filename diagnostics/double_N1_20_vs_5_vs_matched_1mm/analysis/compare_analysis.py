#!/usr/bin/env python3
"""20% vs 5% vs matched pre-K 5%: complete 1-mm leading-bunch comparison."""
from pathlib import Path
from tempfile import TemporaryDirectory
from datetime import datetime,timezone
import argparse,json,sys
import numpy as np
import pandas as pd
from .joined import ExtendedRun
from .fresh import FreshRun
from .matched import MatchedRun
from .chirp_radial import render_extra
from .compare_figures import (curves,laser,wake,spectra_phase,selection_audit,fband,field_charge,
                              injection,frozen_separatrices,fixed_id,overlap)

PROJECT=Path(__file__).resolve().parents[3]
SHARED=("Nz","Nr","Nm","dt","zmin","zmax","rmax","p_rmax","p_zmin","p_zmax",
        "p_nz","p_nr","p_nt","a0","w0","tau","z0","z_foc","lambda0","theta_pol",
        "v_window","window_travel","N_step","diag_period","history_period","last_snapshot",
        "nitrogen_full_end","nitrogen_taper_length","n_N_second","random_seed")

def verify_pair(old,new):
    for name in SHARED:
        a,b=old.config.get(name),new.config.get(name)
        if isinstance(a,(int,float)) and isinstance(b,(int,float)):
            ok=np.isclose(a,b,rtol=1e-12,atol=0)
        else:ok=(a==b)
        if not ok:raise ValueError(f'Numerical/injection mismatch {name}: 20%={a}, 5%={b}')
    assert old.config['N_step']==new.config['N_step']==20000
    if len(old.index)!=400 or len(new.index)!=400 or set(old.index)!=set(new.index):
        raise ValueError('Expected 400 exactly matched field snapshots ending at 19950')
    if len(old.history_index)!=101 or len(new.history_index)!=101:
        raise ValueError('Expected 101 unfiltered histories in each 1-mm run')
    if new.path in (old.path,old.original):raise ValueError('Simulation run directories must be distinct')
    expected_n=11e24*.05/1.3
    if not (np.isclose(old.config['n_N'],1e24,rtol=1e-12) and
            np.isclose(new.config['n_N'],expected_n,rtol=1e-12) and
            np.isclose(2*old.config['n_He']+7*old.config['n_N'],11e24,rtol=1e-12) and
            np.isclose(2*new.config['n_He']+7*new.config['n_N'],11e24,rtol=1e-12)):
        raise ValueError('5%-versus-20% mixture and fully-stripped density mismatch')
    return True

def verify_three(old,new,matched):
    verify_pair(old,new)
    for key in SHARED + ('ramp_length','second_start','second_ramp','second_plateau','second_end','second_density_compensation','n_order','boundaries','helium_level_start','nitrogen_level_start','n_He_accelerator'):
        if key not in old.config or key not in matched.config or old.config[key]!=matched.config[key]:
            raise ValueError(f'Matched run differs in {key}')
    if matched.original_config!=old.manifest['original_parameters'] or matched.reference_fingerprint!=old.manifest['original_fingerprint']:
        raise ValueError('Matched reference differs from the actual 20% run')
    if not np.isclose(matched.config['n_N'],new.config['n_N'],rtol=1e-12,atol=0):raise ValueError('N1 nuclei mismatch')
    if not np.isclose(2*matched.config['n_He']+5*matched.config['n_N'],2*old.config['n_He']+5*old.config['n_N'],rtol=1e-12,atol=0):raise ValueError('Pre-K plateau mismatch')
    if set(matched.index)!=set(old.index) or set(matched.history_index)!=set(old.history_index):raise ValueError('Matched diagnostic iteration mismatch')
    if len({old.original,old.path,new.path,matched.path})!=4:raise ValueError('Run inputs must be distinct')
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
        'fresh5':(a.fresh5 or project/'runs/double_injection_N1_5pct_1mm_run').expanduser().resolve(),
        'matched5':(a.matched5 or project/'runs/double_injection_N1_5pct_matched_preK_1mm_run').expanduser().resolve(),
    }
    dest=(a.output_root or project/'results/comparisons/double_N1_20_vs_5_vs_matched_1mm').expanduser().resolve()
    protect_output(dest,paths.values())
    old=ExtendedRun(paths['original20'],paths['extension20'],a.scan_step)
    new=FreshRun(paths['fresh5'],a.scan_step)
    matched=MatchedRun(paths['matched5'],a.scan_step)
    old.short='20%';old.label='20% N1 · original'
    new.short='5%';new.label='5% N1 · original'
    runs=(old,new,matched);verify_three(*runs)
    print('\nDOUBLE N1 20% vs 5% vs matched 5% · COMPLETE 1 mm LEADING-BUNCH COMPARISON')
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
            package='double_N1_20_vs_5_vs_matched_1mm_v1',
            created_utc=datetime.now(timezone.utc).isoformat(),mode=a.mode,
            cases=['20% N1','20% N2','5% N1','5% N2','5% matched N1','5% matched N2'],
            selection='independent per-run leading charge gap from combined near-axis K>=20 MeV N1+N2',
            beam_metrics='shared within-run longitudinal interval, all radii, forward u_z>=1, K>=20 MeV',
            physics='original pair matches fully stripped density; matched 5% holds original 5% N1 nuclei and 20% pre-K profile; N2 unchanged',
            caution='different initial plasma composition; not a pure beam-loading isolation',
            sources={k:str(v) for k,v in paths.items()},run_metadata=[r.source() for r in runs]),indent=2,default=str))
        (out/'START_HERE.md').write_text("""# N1 20% vs 5% vs matched pre-K 5%, complete leading-bunch comparison

All three use identical numerical resolution, laser and N2 source. The original pair holds fully stripped density fixed; the new case holds N1 nuclei density of the original 5% case and pre-K density of the 20% case fixed. Initial free and fully stripped densities are not both matched. This is not proof of isolated bunch coupling.

0. `00_Run_validation`: original 20% checkpoint overlap; both fresh 5% inputs verified.
1. `01_wake`: shared scales, three-run density and field maps.
2. `02_laser`: laser spot size, peak a_E and optical energy.
3. `03_electrons`: six traces (20% N1/N2; original and matched 5% N1/N2), independently detected leading intervals, spectra, full phase-space and charge-gap overlays.
4. `04_injection`: exact archived density profiles, first-recorded histories, iteration-6000 cohort.
5. `05_separatrix`: separate wake-physics context, not used to choose electron populations.
6. `06_F_band`: same particle-level 20-MeV-band metrics.
7. `07_Field_and_charge`: side-by-side total and separate N1/N2 for each run.
8. `08_peak_electron`: fixed species-local IDs and gathered fields.
9. `09_Source_data`: underlying comparative CSVs.
10. `10_Chirp_and_radial`: additive chirp, residual spread, curvature, shared 0.1% radial gap, beam metrics and FOM; original selection unchanged.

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
    p.add_argument('--fresh5',type=Path)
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

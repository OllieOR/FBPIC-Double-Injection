"""Self-contained synthetic tests of three 1 mm runs and every comparison section."""
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch
import hashlib,json,sys
import numpy as np
from . import tests,tests_complete,compare_figures
from .core import fields,laser as laser_core,separatrix
from .joined import ExtendedRun
from .compare_analysis import verify_three
from .matched import MatchedRun,MATCHED_PROFILE,FINGERPRINT_FILES,MID_PROFILE,MID_FINGERPRINT_FILES,LOW_N,MID_N,HIGH_N
from .chirp_radial import render_extra,chirp,low_charge_radial_gap
from .compare_figures import (curves,laser,wake,spectra_phase,selection_audit,fband,
                              field_charge,injection,frozen_separatrices,fixed_id,overlap)


def archived_source(path,config,fingerprint):
    if fingerprint == 'SHA256_SOURCE_PLUS_REFERENCE':
        fcode=("def code_fingerprint():\n"
               "    from pathlib import Path\n"
               "    import hashlib\n"
               "    p=Path(__file__)\n"
               "    return hashlib.sha256(p.read_bytes()+p.with_name('original_double_reference.json').read_bytes()).hexdigest()\n")
    else:
        fcode=f"def code_fingerprint():return {fingerprint!r}\n"
    source=("import json,numpy as np\n"
            +f"PARAMS=json.loads({json.dumps(json.dumps(config))})\n"
            +"def parameters():return PARAMS\n"
            +fcode
            +"def density_columns(z):\n"
            +"    rise=np.sin(.5*np.pi*np.clip(z/20e-6,0,1))**2\n"
            +"    f=.5*(1+np.cos(np.pi*np.clip((z-100e-6)/10e-6,0,1)))\n"
            +"    g=(.5-.5*np.cos(np.pi*np.clip((z-175e-6)/5e-6,0,1)))*(.5-.5*np.cos(np.pi*np.clip((205e-6-z)/5e-6,0,1)))\n"
            +"    helium=rise*(PARAMS['n_He']*f+PARAMS['n_He_accelerator']*(1-f)-2.5*PARAMS['n_N_second']*g)\n"
            +"    n1=rise*f*PARAMS['n_N']\n"
            +"    n2=rise*g*PARAMS['n_N_second']\n"
            +"    ne0=helium+5*(n1+n2)\n"
            +"    pre=2*helium+5*(n1+n2)\n"
            +"    full=2*helium+7*(n1+n2)\n"
            +"    return np.column_stack((z*1e6,helium,n1,n2,ne0,pre,full))\n")
    (path/'run_input.py').write_text(source)


def make_two(root):
    old,ext=tests.make_project(root)
    ref=json.loads((old/'run_config.json').read_text())
    cfg_old=ref['parameters']
    cfg_ext=json.loads((ext/'extension_manifest.json').read_text())['extension_parameters']
    # Synthetic realistic unfiltered ID histories, as opposed to empty history data.
    tests.write_file(old/'particle_history/hdf5/data.h5',list(range(0,10800,200))+[10750],cfg_old,particles_present=True)
    tests.write_file(ext/'particle_history/hdf5/data.h5',list(range(10000,20000,200))+[19950],cfg_ext,particles_present=True)
    archived_source(old,cfg_old,'test_fingerprint')
    paths=[]
    for name,profile,n,files in [('mid',MID_PROFILE,MID_N,MID_FINGERPRINT_FILES),('low',MATCHED_PROFILE,LOW_N,FINGERPRINT_FILES)]:
        path=root/name;path.mkdir()
        cfg=dict(cfg_ext,profile_name=profile,n_N=n,n_He=(9e24-5*n)/2)
        if name=='mid':cfg.update(n_N_low=LOW_N,n_N_high=HIGH_N)
        (path/'original_double_reference.json').write_text(json.dumps({'parameters':cfg_old,'input_fingerprint':'test_fingerprint'}))
        for f in files[2:]:(path/f).write_text('synthetic fixture')
        archived_source(path,cfg,'SHA256_SOURCE_PLUS_REFERENCE')
        source=path/'run_input.py'
        source.write_text(source.read_text().replace("p.read_bytes()+p.with_name('original_double_reference.json').read_bytes()",f"b''.join(p.with_name(n).read_bytes() for n in {files!r})"))
        fp=hashlib.sha256(b''.join((path/f).read_bytes() for f in files)).hexdigest()
        (path/'run_config.json').write_text(json.dumps(dict(parameters=cfg,case=profile,completed_iteration=20000,input_fingerprint=fp,reference_fingerprint='test_fingerprint')))
        tests.write_file(path/'diags/hdf5/data.h5',range(0,20000,50),cfg,particles_present=True)
        tests.write_file(path/'particle_history/hdf5/data.h5',list(range(0,20000,200))+[19950],cfg,particles_present=True)
        paths.append(path)
    return old,ext,*paths


def run_tests():
    from .core.band import self_test as band_test
    band_test()
    x=np.linspace(-8,-4,101);w=np.ones_like(x);k=100+7*(x+6)+3*(x+6)**2
    frame=SimpleNamespace(laser_um=0.,xi=x,ez_axis=-100+4*x)
    c=chirp(dict(q=w,z=x,K=k,uz=2*k),np.ones(len(x),bool),frame)
    assert np.isclose(c['chirp_K_MeV_per_um'],7.) and np.isclose(c['chirp_uz_per_um'],14.)
    assert np.isclose(c['curvature_K_MeV_per_um2'],6.) and c['quadratic_residual_rms_MeV']<1e-10
    assert np.isclose(c['axis_Ez_slope_GVm_per_um'],4.)
    radius=np.r_[np.linspace(.1,1.9,40),np.linspace(4,4.5,10)]
    assert low_charge_radial_gap(radius,np.ones_like(radius),.05)==(2.,3.)
    with TemporaryDirectory(prefix='double_matched_test_') as td:
        root=Path(td)
        a,b,c,d=make_two(root)
        old=ExtendedRun(a,b,200)
        new=MatchedRun(c,200,mid=True)
        matched=MatchedRun(d,200)
        old.short="20%";old.label="20% N1 · original"
        assert verify_three(old,new,matched)
        # Wrong midpoint and an altered archived reference must be rejected.
        correct=new.config['n_N']
        new.config['n_N']=correct*1.01
        try:verify_three(old,new,matched)
        except ValueError:pass
        else:raise AssertionError('Wrong midpoint accepted')
        new.config['n_N']=correct
        file=c/'midpoint_reference_parameters.json'
        original_bytes=file.read_bytes();file.write_bytes(original_bytes+b'changed')
        try:MatchedRun(c,200,mid=True)
        except ValueError:pass
        else:raise AssertionError('Changed midpoint fingerprint accepted')
        file.write_bytes(original_bytes)
        from .compare_analysis import main
        assert main(['--project',str(root),'--original20',str(a),'--extension20',str(b),'--mid',str(c),'--matched5',str(d),'--dry-run'])==0
        assert not (root/'results').exists()

        assert len(old.index)==len(new.index)==400
        assert len(old.history_index)==len(new.history_index)==101
        assert old.index[9950][0].is_relative_to(a) and old.index[10000][0].is_relative_to(b)
        assert all(new.index[it][0].is_relative_to(c) for it in (0,10000,19950))
        # Paired common leading charge from two nitrogen origins, not first-bucket cut.
        for r in (old,new,matched):r.chosen=[0,2000,6000,10750,14000,18000,19950]
        class FakeSeries:
            def __init__(self,*a,**k):pass
        with patch.dict(sys.modules,{'openpmd_viewer':SimpleNamespace(OpenPMDTimeSeries=FakeSeries)}),\
             patch.object(fields,'read_frame',side_effect=tests_complete.fake_frame),\
             patch.object(laser_core,'laser_measure',side_effect=tests_complete.fake_laser):
            for r in (old,new,matched):r.scan(collect_context=True)
            assert old.beam.scope.eq('leading').all() and new.beam.scope.eq('leading').all()
            out=root/'figures';out.mkdir()
            compare_figures.STAGES=(19950,)
            compare_figures.PLOT_STAGES=(19950,)
            runs=(old,new,matched)
            print('Testing chirp and radial',flush=True);render_extra(runs,out/'10_Chirp_and_radial')
            print('Testing curves',flush=True);curves(runs,out/'03_electrons/02_Leading_evolution')
            print('Testing laser',flush=True);laser(runs,out/'02_laser')
            print('Testing wake',flush=True);wake(runs,out/'01_wake')
            print('Testing selection',flush=True);selection_audit(runs,out/'03_electrons/01_Leading_selection')
            print('Testing spectra & phase',flush=True);spectra_phase(runs,out/'03_electrons/03_Spectra_and_phase');spectra_phase(runs,out/'10_Chirp_and_radial/radial_spectra_and_phase',radial=True)
            print('Testing F_band',flush=True);fband(runs,out/'06_F_band')
            print('Testing field/charge',flush=True);field_charge(runs,out/'07_Field_and_charge')
            print('Testing density profiles and cohort',flush=True);injection(runs,out/'04_injection',with_history=True,with_cohort=True)
            print('Testing separatrix',flush=True)
            with patch.object(separatrix,'contours',return_value=({},'Synthetic model unresolved')):
                frozen_separatrices(runs,out/'05_separatrix')
            print('Testing fixed ID',flush=True);fixed_id(runs,out/'08_peak_electron',sample_step=200)
            print('Testing 20% restart overlap',flush=True);overlap(runs,out/'00_Run_validation')
        expected=('00_Run_validation','01_wake','02_laser','03_electrons','04_injection',
                  '05_separatrix','06_F_band','07_Field_and_charge','08_peak_electron')
        assert all((out/s).exists() for s in expected)
        assert (out/'03_electrons/03_Spectra_and_phase/01_Spectra_K20_20_vs_mid_vs_5matched.png').is_file()
        assert (out/'10_Chirp_and_radial/12_Final_N1_density_scan.png').is_file()
        assert (out/'03_electrons/01_Leading_selection/02_Charge_gap_19950.png').is_file()
        assert (out/'07_Field_and_charge/02_MidN1_matched_preK_N1_N2_19950.png').is_file()
        assert not any('bucket' in p.name.lower() for p in (out/'03_electrons').rglob('*.png'))
        print('THREE DOUBLE-INJECTION SYNTHETIC END-TO-END PASSED:',len(list(out.rglob('*.png'))),
              'figures; full 00–08, all six N1/N2, 400/101 reader, density profiles and fixed ID.',flush=True)

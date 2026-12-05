"""Reader for the actual matched-pre-K simulation input and saved snapshots."""
import hashlib,json
import numpy as np
from .reader import RecordedRun
from .joined import cadence_check
from .core import measurements

MATCHED_PROFILE='N1_5pct_reference_matched_preK_SecondN175_205_1mm'
FINGERPRINT_FILES=('run_input.py','original_double_reference.json','reference_20pct_density.csv','reference_5pct_density.csv')

MID_PROFILE='Mid_N1_matched_preK_SecondN175_205_1mm'
MID_FINGERPRINT_FILES=FINGERPRINT_FILES+('midpoint_reference_parameters.json',)
LOW_N=11e24*.05/1.3
HIGH_N=1e24
MID_N=(LOW_N+HIGH_N)/2

class MatchedRun(RecordedRun):
    def __init__(self,path,step,*,mid=False):
        profile=MID_PROFILE if mid else MATCHED_PROFILE
        label='Mid-N1 matched' if mid else '5% N1 · matched pre-K'
        super().__init__(path,label,profile,step,require_complete=True)
        self.is_double=True;self.is_fresh=True;self.short='Mid-N1 matched' if mid else '5% matched'
        self.fingerprint_files=MID_FINGERPRINT_FILES if mid else FINGERPRINT_FILES
        cfg=self.config
        record=json.loads((self.path/'run_config.json').read_text())
        if record.get('case')!=profile or record.get('smoke_test_only'):
            raise ValueError('Wrong matched run or smoke test')
        fp=hashlib.sha256(b''.join((self.path/name).read_bytes() for name in self.fingerprint_files)).hexdigest()
        if fp!=record.get('input_fingerprint'):raise ValueError('Matched run fingerprint mismatch')
        ref=json.loads((self.path/'original_double_reference.json').read_text())
        if record.get('reference_fingerprint')!=ref.get('input_fingerprint'):
            raise ValueError('Matched source reference fingerprint mismatch')
        self.original_config=ref['parameters'];self.reference_fingerprint=ref.get('input_fingerprint')
        allowed={'n_N','n_He','n_He_accelerator','profile_name','p_zmax','window_travel','N_step','last_snapshot','n_N2_gas_fraction_first'}
        self.changed_keys=sorted(k for k,v in self.original_config.items() if cfg.get(k)!=v)
        if set(self.changed_keys)-allowed:raise ValueError(f'Unapproved matched parameter changes: {self.changed_keys}')
        n=MID_N if mid else LOW_N
        if mid:
            for key,value in {'n_N_low':LOW_N,'n_N_high':HIGH_N}.items():
                if not np.isclose(cfg[key],value,rtol=1e-12,atol=0):raise ValueError(f'Mid-N1 endpoint {key} differs')
        for key,value in {'n_N':n,'n_He':(9e24-5*n)/2,'n_N_second':.2e24,'n_He_accelerator':5.5e24,'N_step':20000,'last_snapshot':19950,'window_travel':.001,'p_zmax':.0012}.items():
            if not np.isclose(cfg[key],value,rtol=1e-12,atol=0):raise ValueError(f'Matched parameter {key} differs: {cfg[key]}')
        self.history_index=measurements.file_index(self.path/'particle_history/hdf5')
        cadence_check(self.index,0,19950,int(cfg['diag_period']),'Matched fields')
        cadence_check(self.history_index,0,19800,int(cfg['history_period']),'Matched history',extra_final=19950)
        for i,(_,t) in self.history_index.items():
            if not np.isclose(t,i*cfg['dt'],rtol=1e-7,atol=1e-18):raise ValueError(f'Matched history time mismatch at {i}')
        self.chosen=sorted(set(self.chosen)|set(self.history_index))
    def source(self):
        d=super().source();d.update(input_kind='fresh_from_iteration_zero',source_match=f'{len(self.fingerprint_files)}-file SHA256 verified',approved_changes=self.changed_keys);return d

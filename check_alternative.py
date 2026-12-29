"""Audit whether Zhao's Fig. 1b provides per-sample calibrated field coordinates."""
import argparse
import hashlib
import json
from pathlib import Path
import zipfile
import numpy as np


def audit(file):
    if file.stat().st_size!=75996793:
        raise ValueError('wrong size')
    raw=file.read_bytes()
    if hashlib.md5(raw,usedforsecurity=False).hexdigest()!='7ba06752e762add8ccd7f7d7f4c1d25e':
        raise ValueError('wrong record')
    result=dict(source='10.5281/zenodo.12747633',license='CC BY 4.0',
                sha256=hashlib.sha256(raw).hexdigest(),traces=[])
    with zipfile.ZipFile(file) as z:
        for i in z.infolist():
            if not (i.filename.startswith('Fig.1/Fig. 1b/') and i.filename.endswith('.txt')):
                continue
            if i.file_size>2000000:
                raise ValueError('unexpected member size')
            with z.open(i) as stream:
                notes=[stream.readline().decode().strip() for _ in range(10)]
                headers=stream.readline().decode().strip().split('\t')
                if headers[3]!='B_set (T)' or headers[9]!='V_dmm_1 (V)' or headers[11]!='V_dmm_3 (V)':
                    raise ValueError('unknown channel assignment')
                b,d1,d3=np.loadtxt(stream,delimiter='\t',usecols=[3,9,11]).T
            if len(np.unique(b))!=1 or np.any(d3<=0):
                raise ValueError('unexpected control signal')
            # In-phase voltage in µV is 5 times DMM1. Shunt voltage is 2 times DMM3.
            resistance=10000*5*d1/(2*d3)
            result['traces'].append(dict(member=i.filename,rows=len(b),distinct_field_settings=1,
                B_set_T=b[0],Rxy_first_ohm=resistance[0],Rxy_last_ohm=resistance[-1],
                decision='exclude, no calibrated field per row'))
    if len(result['traces'])!=4:
        raise ValueError('incomplete Fig. 1b')
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('file',type=Path)
    p.add_argument('--out',type=Path,default=Path('measured/alternative.json'))
    args=p.parse_args()
    args.out.parent.mkdir(exist_ok=True,parents=True)
    args.out.write_text(json.dumps(audit(args.file),indent=2)+'\n')

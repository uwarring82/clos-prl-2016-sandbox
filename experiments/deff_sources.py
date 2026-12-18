# SPDX-License-Identifier: MIT
"""Read-only provenance check of historical plotters, workspaces and author source packages.

Run with a checkout of uwarring82/iontrap-dynamics at
b7f1d7bea783d98119781ff2966b3939f9958346 and the two arXiv source packages.
Search serialized workspace
bytes for exact vector matches. No execution of MATLAB code. The byte
search cannot prove that a particular object or figure was displayed.
Prepared with OpenAI Codex.
"""
import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import warnings
import re
import sys
import tarfile

import pymupdf as fitz

sys.path.insert(0, str(Path(__file__).resolve().parent))
from deff_history import checked

from scipy.io import loadmat
from scipy.io.matlab import MatReadWarning


FILES = {
    'nions3_allinone_nbar05_t10fix.mat':
        '9de12a47035477df73e4a9d3eedce0a016a7a0054c584c0c24b79a60b58d0ed1',
    'nions4_allinone_nbar05_t10omega.mat':
        '57ec192207678f70b93667b977ee580130898bf1d5c2a023707e16a6d051b829',
    'nions4_allinone_nbar05_t10omega_opt.mat':
        '4e5c1cb1f74bf98fbdb6a3fc4ee4579b6ad6e01463465deaeb25b482af98ff75',
}


def info(root):
    base = root / 'legacy' / 'clos 2016 prl' / 'GC collection' / 'matlabscripts'
    data = {}
    for name, digest in FILES.items():
        raw = (base / name).read_bytes()
        if sha256(raw).hexdigest() != digest:
            raise ValueError(f'Unexpected file {name}')
        with warnings.catch_warnings():
            # SciPy calls several opaque graphics handles "None". Only named
            # arrays and the complete function workspace byte stream are used.
            warnings.filterwarnings('ignore', 'Duplicate variable name "None"', MatReadWarning)
            data[name] = loadmat(BytesIO(raw), squeeze_me=True)
    opt = data['nions4_allinone_nbar05_t10omega_opt.mat']
    blob = opt['__function_workspace__'].tobytes()
    for name, a in data.items():
        x = a['svals'][:, 0]
        cols = slice(1, None, 4)
        mean = a['svals'][:, cols].T
        diff = mean-a['ETHvals'][:, cols].T
        sd = a['varvals'][:, cols].T
        # The three sets of vectors used in plot_nions{,4}_allinone.m.
        hits = [sum(v.astype('<f8').tobytes() in blob for v in group)
                for group in (mean, diff, sd)]
        yield dict(file=name, header=a['__header__'].decode(), shape=a['svals'].shape,
                   N=int(a['N']), axial_MHz=float(a['omegaAx']),
                   grid_MHz=[float(x[0]), float(x[1]-x[0]), float(x[-1])],
                   vectors_found_in_opt_workspace=hits)


PLOTTERS = {
    'plot_nions_allinone.m':
        'b23b94943cbe9ffd1ef46eaecfe0731600262dbc9a72df2fbd13d7b289afb8f9',
    'plot_nions4_allinone.m':
        '0b2be7a60e5aeecf9aa1576bfed57fb892162d632b87a0f1a311bd9e9cbb8c6d',
    'script_omegaz_nions_allinone.m':
        '9ddc35708eac3608d687508e92275cbca3c39b87e5849ae15bba8180152e2f53',
}
ARCHIVES = {
    'v1': '2edb9c8dafda3a937bd40c8bbbcee0eac789024f6644d7fd2921f04712a6bf31',
    'v2': 'fa9f1b71f52330af478b1e59f1d7f21bfa3a38fc0b5917b4bab4fef3a59997f3',
}


def paper(path, version):
    # Read individual members in memory. Do not execute TeX or PostScript.
    data = path.read_bytes()
    if sha256(data).hexdigest() != ARCHIVES[version]:
        raise ValueError(f'Unexpected {version} source archive')
    entries = []
    with tarfile.open(fileobj=BytesIO(data), mode='r:gz') as archive:
        for member in archive:
            if not member.isfile():
                raise ValueError('Unexpected archive member')
            raw = archive.extractfile(member).read()
            d = dict(name=member.name, sha256=sha256(raw).hexdigest())
            if member.name.endswith('.eps'):
                # Stop before embedded font records which have their own dates.
                header = raw[:2048].split(b'%%EndComments')[0]
                for label in ('Title', 'CreationDate', 'Creator'):
                    m = re.search(rb'^%%'+label.encode()+rb': *(.+)$', header, re.M)
                    if m:
                        d[label] = m[1].decode('latin1').strip()
                d['pgf_operators'] = b'/pgf' in raw
            if member.name.endswith('.pdf'):
                with fitz.open(stream=raw, filetype='pdf') as doc:
                    d.update({k: doc.metadata[k] for k in ('creator', 'producer', 'creationDate')})
            if member.name.endswith('.tex'):
                d['includes'] = [v.decode('ascii') for v in re.findall(
                    rb'\\includegraphics(?:\[[^]]*\])?\{([^}]+)\}', raw)]
            entries.append(d)
    return dict(sha256=ARCHIVES[version], contents=entries)


def scripts(root):
    base = root / 'legacy' / 'clos 2016 prl' / 'GC collection' / 'matlabscripts'
    out = []
    for name, digest in PLOTTERS.items():
        text = checked(base / name, digest).read_text(encoding='latin1')
        files = sorted(set(re.findall(r"([a-zA-Z0-9_]+\.(?:mat|pdf))", text)))
        out.append(dict(file=name, sha256_lf=digest, mentioned_files=files))
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dynamics_checkout', type=Path)
    parser.add_argument('v1_source', type=Path)
    parser.add_argument('v2_source', type=Path)
    args = parser.parse_args()
    result = dict(plotters=scripts(args.dynamics_checkout),
                  workspaces=list(info(args.dynamics_checkout)),
                  author_v1=paper(args.v1_source, 'v1'), author_v2=paper(args.v2_source, 'v2'))
    print(json.dumps(result, indent=2, allow_nan=False))

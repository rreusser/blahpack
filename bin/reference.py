"""The reference Fortran sources: one version, one place (ticket 0137).

Python mirror of bin/lib/reference.cjs; both read data/reference.json.
BLAS comes from the same LAPACK release, under BLAS/SRC.
"""

import json
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
with open(os.path.join(ROOT, 'data', 'reference.json')) as _f:
    _REF = json.load(_f)

VERSION = _REF['lapack']
LAPACK_DIR = os.path.join(ROOT, 'data', 'lapack-' + VERSION)
SRC = os.path.join(LAPACK_DIR, 'SRC')
INSTALL = os.path.join(LAPACK_DIR, 'INSTALL')
BLAS = os.path.join(LAPACK_DIR, 'BLAS', 'SRC')

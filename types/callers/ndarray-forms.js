/**
* Type fixture for the generated ndarray-object forms (ticket 0111): stdlib
* ndarrays, typed as `@stdlib/ndarray/zeros` returns them, pass to each form
* with no cast, and an ndarray of the wrong dtype is a type error. Checked
* by `npm run typecheck:callers` (tsconfig.callers.json); never run.
*/

import zeros from '@stdlib/ndarray/zeros/lib/index.js';
import zggev from '../../lib/lapack/zggev/lib/ndarray.js';
import dgesv from '../../lib/lapack/dgesv/lib/ndarray.js';
import dstevx from '../../lib/lapack/dstevx/lib/ndarray.js';

const A = zeros( [ 3, 3 ], { 'dtype': 'complex128' } );
const B = zeros( [ 3, 3 ], { 'dtype': 'complex128' } );
const r1 = zggev( 'compute-vectors', 'no-vectors', A, B );
/** @type {number} */
const info1 = r1.info;
/** @type {import('@stdlib/types/ndarray').complex128ndarray} */
const alpha = r1.ALPHA;

const D = zeros( [ 3, 3 ], { 'dtype': 'float64' } );
const X = zeros( [ 3, 2 ], { 'dtype': 'float64' } );
const r2 = dgesv( D, X, { 'IPIV': zeros( [ 3 ], { 'dtype': 'int32' } ) } );
/** @type {import('@stdlib/types/ndarray').int32ndarray} */
const ipiv = r2.IPIV;

const d = zeros( [ 4 ], { 'dtype': 'float64' } );
const e = zeros( [ 3 ], { 'dtype': 'float64' } );
/** @type {number} */
const m = dstevx( 'compute-vectors', 'all', d, e, 0, 0, 1, 4, 0 ).m;

// @ts-expect-error -- float64 is not complex128
zggev( 'compute-vectors', 'no-vectors', D, B );

// @ts-expect-error -- IPIV must be int32
dgesv( D, X, { 'IPIV': zeros( [ 3 ], { 'dtype': 'float64' } ) } );

// @ts-expect-error -- not an option value
zggev( 'compute-everything', 'no-vectors', A, B );

export { info1, alpha, ipiv, m };

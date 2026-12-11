/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/**
* Compute selected eigenvalues and, optionally, eigenvectors of a real symmetric tridiagonal matrix using the MRRR algorithm.
*
* ## Notes
*
* -   `ISUPPZ` is 0-based (the reference's is 1-based): eigenvector `i` is
*     nonzero only in rows `ISUPPZ[2i]` through `ISUPPZ[2i+1]`. The scalar
*     indices `il` and `iu` stay 1-based, as in the reference.
* -   `m` is a length-1 `Int32Array` output; `tryrac` is a length-1
*     `Uint8Array` input/output flag (nonzero means true), cleared on exit
*     when the matrix does not define its eigenvalues to high relative
*     accuracy (only for `N > 2`).
* -   `nzc = -1` is the reference's query for the number of columns of `Z`:
*     the minimum is written to the first element of `Z`. The workspace query
*     (`LWORK = -1`) has no counterpart: pass `null` for `WORK`/`IWORK` to
*     have them allocated; on exit their first elements hold the minimum
*     lengths.
* -   `d` and `e` are overwritten.
*
* @module @rreusser/blahpack/lapack/dstemr
*
* @example
* import dstemr from '@rreusser/blahpack/lapack/dstemr';
*
* // The 4-by-4 matrix with 2 on the diagonal and -1 off the diagonal:
* var d = new Float64Array( [ 2.0, 2.0, 2.0, 2.0 ] );
* var e = new Float64Array( [ -1.0, -1.0, -1.0, 0.0 ] );
* var m = new Int32Array( 1 );
* var w = new Float64Array( 4 );
* var Z = new Float64Array( 16 );
* var ISUPPZ = new Int32Array( 8 );
* var tryrac = new Uint8Array( [ 1 ] );
*
* var info = dstemr( 'column-major', 'compute-vectors', 'all', 4, d, 1, e, 1, 0.0, 0.0, 0, 0, m, w, 1, Z, 4, 4, ISUPPZ, 1, tryrac, null, null );
* // returns 0
*
* // m => <Int32Array>[ 4 ]
* // w => <Float64Array>[ ~0.382, ~1.382, ~2.618, ~3.618 ]
*/

// MODULES //

import setReadOnly from '@stdlib/utils/define-nonenumerable-read-only-property/lib/index.js';
import dstemr from './dstemr.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dstemr, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dstemr & { strided: typeof strided }} */ ( dstemr );
export { strided };

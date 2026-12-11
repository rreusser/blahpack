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
* Compute selected eigenvalues and, optionally, eigenvectors of a real symmetric tridiagonal matrix using the MRRR algorithm, with the eigenvectors stored in a complex matrix.
*
* ## Notes
*
* -   The eigenvectors are real; they are returned in a `Complex128Array` with zero imaginary parts, ready for back-transformation by `zunmtr` or `zupmtr`.
* -   `ISUPPZ` holds 0-based rows (the reference stores 1-based ones); `il` and `iu` stay 1-based eigenvalue indices, as in the reference.
* -   The output scalar `m` is a length-1 `Int32Array`; the in/out flag `tryrac` is a length-1 `Uint8Array` (nonzero for true), set to `0` when the matrix does not define its eigenvalues to high relative accuracy.
* -   `e` has length `N`: its last element is used as workspace. `d` and `e` are overwritten.
* -   `nzc = -1` queries the number of columns of `Z` needed: it is stored in the real part of the first element of `Z`. The workspace query of the reference (`LWORK = -1`) has no counterpart: the wrapper allocates `null` workspaces.
*
* @module @rreusser/blahpack/lapack/zstemr
*
* @example
* import Complex128Array from '@stdlib/array/complex128/lib/index.js';
* import zstemr from '@rreusser/blahpack/lapack/zstemr';
*
* var d = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
* var e = new Float64Array( [ 1.0, 1.0, 1.0, 0.0 ] );
* var m = new Int32Array( 1 );
* var w = new Float64Array( 4 );
* var Z = new Complex128Array( 16 );
* var ISUPPZ = new Int32Array( 8 );
* var tryrac = new Uint8Array( [ 1 ] );
*
* var info = zstemr( 'column-major', 'compute-vectors', 'all', 4, d, 1, e, 1, 0.0, 0.0, 0, 0, m, w, 1, Z, 4, 4, ISUPPZ, 1, tryrac, null, null );
* // returns 0
*
* // m => Int32Array( [ 4 ] )
* // w => Float64Array( [ ~0.2547, ~1.8227, ~3.1773, ~4.7453 ] )
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import zstemr from './zstemr.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zstemr, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zstemr & { strided: typeof strided }} */ ( zstemr );
export { strided };

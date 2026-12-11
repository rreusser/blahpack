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
* Computes the base representations `L*D*L^T` and eigenvalue approximations for the unreduced blocks of a symmetric tridiagonal matrix.
*
* ## Notes
*
* -   This is the first stage of the MRRR algorithm (`dstemr`): it splits `T` into unreduced blocks, and for each block finds a shift `sigma` and a definite factorization `T - sigma*I = L*D*L^T`, returned in `d` and `e` (the shift is stored in `e` at the last row of each block), with approximations to the wanted eigenvalues of `L*D*L^T` in `w`, `WERR` and `WGAP`.
* -   `ISPLIT`, `IBLOCK` and `INDEXW` are 0-based: `ISPLIT[k]` is the last row of block `k`, `IBLOCK[j]` the block of eigenvalue `j` and `INDEXW[j]` its index within that block. Past the eigenvalues found, `IBLOCK` and `INDEXW` hold -1 (the reference stores 0).
* -   `il` and `iu` are 1-based, as in the reference.
* -   `vl`, `vu`, `nsplit`, `m` and `pivmin` are length-1 arrays. For `range` `'all'` and `'index'`, `vl` and `vu` are set on exit to an interval containing the wanted eigenvalues.
*
* @module @rreusser/blahpack/lapack/dlarre
*
* @example
* import dlarre from '@rreusser/blahpack/lapack/dlarre';
*
* var N = 3;
* var d = new Float64Array( [ 2.0, 2.0, 2.0 ] );
* var e = new Float64Array( [ -1.0, -1.0, 0.0 ] );
* var E2 = new Float64Array( [ 1.0, 1.0, 0.0 ] );
* var m = new Int32Array( 1 );
* var w = new Float64Array( N );
*
* var info = dlarre( 'all', N, new Float64Array( 1 ), new Float64Array( 1 ), 1, N, d, 1, e, 1, E2, 1, 1.0e-8, 1.0e-10, 2.220446049250313e-16, new Int32Array( 1 ), new Int32Array( N ), 1, m, w, 1, new Float64Array( N ), 1, new Float64Array( N ), 1, new Int32Array( N ), 1, new Int32Array( N ), 1, new Float64Array( 2 * N ), 1, new Float64Array( 1 ), null, null );
* // returns 0
*
* var M = m[ 0 ];
* // returns 3
*/

// MODULES //

import setReadOnly from '@stdlib/utils/define-nonenumerable-read-only-property/lib/index.js';
import dlarre from './dlarre.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dlarre, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dlarre & { strided: typeof strided }} */ ( dlarre );
export { strided };

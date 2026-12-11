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
* Compute the eigenvectors of the tridiagonal matrix `T = L*D*L^T` given `L`, `D` and approximations to the eigenvalues of `L*D*L^T`.
*
* ## Notes
*
* -   This is the second stage of the MRRR algorithm (`dstemr`): the root
*     representations in `d` and `l`, and the eigenvalue approximations in
*     `w`, `WERR` and `WGAP`, are those `dlarre` computes.
* -   The index arrays `ISPLIT`, `IBLOCK`, `INDEXW` and `ISUPPZ` are 0-based
*     (the reference's are 1-based). The scalar indices `dol` and `dou` stay
*     1-based, as in the reference.
* -   `d`, `l`, `w`, `WERR` and `WGAP` are overwritten.
*
* @module @rreusser/blahpack/lapack/dlarrv
*
* @example
* import dlarrv from '@rreusser/blahpack/lapack/dlarrv';
*
* // A diagonal 3-by-3 matrix: three 1-by-1 blocks with zero shifts
* var d = new Float64Array( [ 1.0, 3.0, 5.0 ] );
* var l = new Float64Array( [ 0.0, 0.0, 0.0 ] );
* var w = new Float64Array( [ 1.0, 3.0, 5.0 ] );
* var WERR = new Float64Array( 3 );
* var WGAP = new Float64Array( [ 2.0, 2.0, 0.0 ] );
* var ISPLIT = new Int32Array( [ 0, 1, 2 ] );
* var IBLOCK = new Int32Array( [ 0, 1, 2 ] );
* var INDEXW = new Int32Array( [ 0, 0, 0 ] );
* var GERS = new Float64Array( [ 1.0, 1.0, 3.0, 3.0, 5.0, 5.0 ] );
* var Z = new Float64Array( 9 );
* var ISUPPZ = new Int32Array( 6 );
*
* var info = dlarrv( 'column-major', 3, 0.0, 6.0, d, 1, l, 1, 2.2e-308, ISPLIT, 1, 3, 1, 3, 1.0e-3, 1.0e-8, 1.0e-10, w, 1, WERR, 1, WGAP, 1, IBLOCK, 1, INDEXW, 1, GERS, 1, Z, 3, ISUPPZ, 1, null, null );
* // returns 0
*
* // Z => <Float64Array>[ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 ]
*/

// MODULES //

import setReadOnly from '@stdlib/utils/define-nonenumerable-read-only-property/lib/index.js';
import dlarrv from './dlarrv.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dlarrv, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dlarrv & { strided: typeof strided }} */ ( dlarrv );
export { strided };

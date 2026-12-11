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
* Compute the eigenvectors of the tridiagonal matrix `T = L*D*L^T`, given `L`, `D` and approximations to its eigenvalues, as the columns of a complex matrix.
*
* ## Notes
*
* -   The inputs are the outputs of `dlarre`: the representation of each block in `d` and `l` (with the block's shift in `l` at the block's last row), and eigenvalue approximations `w` relative to that shift. On exit `w` holds the eigenvalues of `T`.
* -   The eigenvectors are real; they are returned in a `Complex128Array` with zero imaginary parts (the back-transformation step of `zstemr`).
* -   `ISPLIT`, `IBLOCK`, `INDEXW` and `ISUPPZ` hold 0-based indices (the reference stores 1-based ones); `dol` and `dou` stay 1-based eigenvalue indices, as in the reference.
* -   `d` and `l` are overwritten when the representation tree has more than one level.
*
* @module @rreusser/blahpack/lapack/zlarrv
*
* @example
* import Complex128Array from '@stdlib/array/complex128/lib/index.js';
* import zlarrv from '@rreusser/blahpack/lapack/zlarrv';
*
* // The representation L*D*L^T - sigma*I of T = [ 1, 0.5; 0.5, 3 ] that dlarre returns (sigma = l[1]), with its eigenvalue approximations relative to sigma:
* var d = new Float64Array( [ -2.1180339902640104, -1.598494794863291e-9 ] );
* var l = new Float64Array( [ -0.23606797733103202, 3.118033990264011 ] );
* var w = new Float64Array( [ -2.2360679790139053, -1.514116002087561e-9 ] );
* var WERR = new Float64Array( [ 1.3766092401058425e-15, 9.321479036540918e-25 ] );
* var WGAP = new Float64Array( [ 2.236067977499788, 0.38196601125010515 ] );
* var ISPLIT = new Int32Array( [ 1 ] );
* var IBLOCK = new Int32Array( [ 0, 0 ] );
* var INDEXW = new Int32Array( [ 0, 1 ] );
* var GERS = new Float64Array( [ 0.5, 1.5, 2.5, 3.5 ] );
* var Z = new Complex128Array( 4 );
* var ISUPPZ = new Int32Array( 4 );
*
* var info = zlarrv( 'column-major', 2, 0.5, 3.5, d, 1, l, 1, 2.2250738585072014e-308, ISPLIT, 1, 2, 1, 2, 1.0e-3, 1.4901161193847656e-8, 7.450580596923828e-11, w, 1, WERR, 1, WGAP, 1, IBLOCK, 1, INDEXW, 1, GERS, 1, Z, 2, ISUPPZ, 1, null, null );
*
* // returns 0
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import zlarrv from './zlarrv.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zlarrv, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zlarrv & { strided: typeof strided }} */ ( zlarrv );
export { strided };

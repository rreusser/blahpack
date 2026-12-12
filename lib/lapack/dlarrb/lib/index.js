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
* Provides limited bisection to locate eigenvalues of a symmetric tridiagonal matrix for more accuracy.
*
* ## Notes
*
* -   The symmetric tridiagonal matrix `T` is represented by its factorization `T - sigma*I = L*D*L^T`, where `D` is stored in `d` and the off-diagonal terms `L(i)*L(i)*D(i)` are stored in `LLD`.
* -   Given initial eigenvalue approximations in `w` with error bounds `WERR`, the routine refines eigenvalues `ifirst` through `ilast` using bisection driven by `dlaneg` Sturm counts.
* -   `ifirst`, `ilast`, and `twist` are 0-based; `twist` values outside `[0, N-1]` (e.g., `-1`) select `N-1`.
* -   Returns `0` on success.
*
* @module @rreusser/blahpack/lapack/dlarrb
*
* @example
* import dlarrb from '@rreusser/blahpack/lapack/dlarrb';
*
* var d = new Float64Array( [ 1.0, 3.0, 5.0, 7.0 ] );
* var LLD = new Float64Array( [ 0.0, 0.0, 0.0, 0.0 ] );
* var w = new Float64Array( [ 1.1, 2.9, 5.2, 6.8 ] );
* var WERR = new Float64Array( [ 0.5, 0.5, 0.5, 0.5 ] );
* var WGAP = new Float64Array( [ 1.5, 1.5, 1.5, 0.0 ] );
* var WORK = new Float64Array( 8 );
* var IWORK = new Int32Array( 8 );
*
* // T = diag( 1, 3, 5, 7 ); refine the approximations in `w` by bisection:
* var info = dlarrb( 4, d, 1, LLD, 1, 0, 3, 1.0e-8, 1.0e-14, 0, w, 1, WGAP, 1, WERR, 1, WORK, IWORK, 2.2e-308, 6.0, -1 );
* // returns 0
* // w => <Float64Array>[ ~1.0, ~3.0, ~5.0, ~7.0 ]
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import dlarrb from './dlarrb.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dlarrb, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dlarrb & { strided: typeof strided }} */ ( dlarrb );
export { strided };

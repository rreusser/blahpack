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
* Generates an elementary reflector (Householder matrix) with non-negative β.
*
* ## Notes
*
* -   Unlike `dlarfg`, on exit the scalar `beta` written to `alpha` is guaranteed to be non-negative. When `x` is (relatively) zero and `alpha` is negative, `tau` is set to `2.0` and `alpha` is flipped to `-alpha` (non-negative). When `x` is zero and `alpha` is non-negative, `tau` is set to `0.0`.
*
* @module @rreusser/blahpack/lapack/dlarfgp
*
* @example
* import dlarfgp from '@rreusser/blahpack/lapack/dlarfgp';
*
* var alpha = new Float64Array( [ 3.0 ] );
* var x = new Float64Array( [ 4.0, 0.0, 0.0 ] );
* var tau = new Float64Array( 1 );
*
* dlarfgp( 4, alpha, x, 1, tau );
* // alpha => <Float64Array>[ 5.0 ]
* // tau => <Float64Array>[ 0.4 ]
* // x => <Float64Array>[ -2.0, 0.0, 0.0 ]
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import dlarfgp from './dlarfgp.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dlarfgp, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dlarfgp & { strided: typeof strided }} */ ( dlarfgp );
export { strided };

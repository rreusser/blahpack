/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import discreteUniform from '@stdlib/random/array/discrete-uniform/lib/index.js';
import ztrcon from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;

// Random complex upper triangular matrix (column-major) with a dominant diagonal:
const A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
const Av = reinterpret( A, 0 );
let i;
for ( i = 0; i < N; i++ ) {
	Av[ 2 * ( ( i * N ) + i ) ] += 20.0;
}
const RCOND = new Float64Array( 1 );
const WORK = new Complex128Array( 2 * N );
const RWORK = new Float64Array( N );

// Using the standard interface:
let info = ztrcon( 'column-major', 'one-norm', 'upper', 'non-unit', N, A, N, RCOND, WORK, RWORK );
console.log( info, RCOND[ 0 ] );

// Using the strided interface:
info = ztrcon.strided( 'inf-norm', 'upper', 'non-unit', N, A, 1, N, 0, RCOND, WORK, 1, 0, RWORK, 1, 0 );
console.log( info, RCOND[ 0 ] );

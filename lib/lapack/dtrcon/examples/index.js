/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import discreteUniform from '@stdlib/random/array/discrete-uniform/lib/index.js';
import dtrcon from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;

// Random upper triangular matrix (column-major) with a dominant diagonal:
const A = discreteUniform( N * N, -10, 10, opts );
let i;
for ( i = 0; i < N; i++ ) {
	A[ ( i * N ) + i ] += 20.0;
}
const RCOND = new Float64Array( 1 );
const WORK = new Float64Array( 3 * N );
const IWORK = new Int32Array( N );

// Using the standard interface:
let info = dtrcon( 'column-major', 'one-norm', 'upper', 'non-unit', N, A, N, RCOND, WORK, IWORK );
console.log( info, RCOND[ 0 ] );

// Using the strided interface:
info = dtrcon.strided( 'inf-norm', 'upper', 'non-unit', N, A, 1, N, 0, RCOND, WORK, 1, 0, IWORK, 1, 0 );
console.log( info, RCOND[ 0 ] );

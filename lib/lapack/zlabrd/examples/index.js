/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import discreteUniform from '@stdlib/random/array/discrete-uniform/lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zlabrd from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const M = 4;
const N = 3;
const nb = 2;

// Using the standard interface (row-major `M`-by-`N` matrix `A`; `X` is `M`-by-`nb` and `Y` is `N`-by-`nb`):
let A = new Complex128Array( discreteUniform( 2 * M * N, -10, 10, opts ) );
let d = new Float64Array( nb );
let e = new Float64Array( nb );
let TAUQ = new Complex128Array( nb );
let TAUP = new Complex128Array( nb );
let X = new Complex128Array( M * nb );
let Y = new Complex128Array( N * nb );
zlabrd( 'row-major', M, N, nb, A, N, d, 1, e, 1, TAUQ, 1, TAUP, 1, X, nb, Y, nb );
console.log( d, e ); // eslint-disable-line no-console

// Using the strided interface (column-major):
A = new Complex128Array( discreteUniform( 2 * M * N, -10, 10, opts ) );
d = new Float64Array( nb );
e = new Float64Array( nb );
TAUQ = new Complex128Array( nb );
TAUP = new Complex128Array( nb );
X = new Complex128Array( M * nb );
Y = new Complex128Array( N * nb );
zlabrd.strided( M, N, nb, A, 1, M, 0, d, 1, 0, e, 1, 0, TAUQ, 1, 0, TAUP, 1, 0, X, 1, M, 0, Y, 1, N, 0 );
console.log( d, e ); // eslint-disable-line no-console

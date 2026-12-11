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
import dtrexc from './../lib/index.js';

const ifst = new Int32Array( 1 );
const ilst = new Int32Array( 1 );

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const T = discreteUniform( N * N, -10, 10, opts );
const Q = discreteUniform( N * N, -10, 10, opts );
const WORK = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
ifst[ 0 ] = 0;
ilst[ 0 ] = 0;
let out = {
	'info': dtrexc( 'column-major', 'update', N, T, N, Q, N, ifst, ilst, WORK ),
	'ifst': ifst[ 0 ],
	'ilst': ilst[ 0 ]
};
console.log( out );

// Using the strided interface:
ifst[ 0 ] = 0;
ilst[ 0 ] = 0;
out = {
	'info': dtrexc.strided( 'update', N, T, N, 1, 0, Q, N, 1, 0, ifst, ilst, WORK, 1, 0 ),
	'ifst': ifst[ 0 ],
	'ilst': ilst[ 0 ]
};
console.log( out );

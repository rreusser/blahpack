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
import dpbequ from './../lib/index.js';

const scond = new Float64Array( 1 );
const amax = new Float64Array( 1 );

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const AB = discreteUniform( N * N, -10, 10, opts );
const s = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
let out = {
	'info': dpbequ( 'column-major', 'upper', N, 1, AB, N, s, 1, scond, amax ),
	'scond': scond[ 0 ],
	'amax': amax[ 0 ]
};
console.log( out );

// Using the strided interface:
out = {
	'info': dpbequ.strided( 'upper', N, 1, AB, N, 1, 0, s, 1, 0, scond, amax ),
	'scond': scond[ 0 ],
	'amax': amax[ 0 ]
};
console.log( out );

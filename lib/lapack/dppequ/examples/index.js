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
import dppequ from './../lib/index.js';

const scond = new Float64Array( 1 );
const amax = new Float64Array( 1 );

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const AP = discreteUniform( N, -10, 10, opts );
const s = discreteUniform( N, -10, 10, opts );

// Using the standard interface:
let out = {
	'info': dppequ( 'column-major', 'upper', N, AP, s, 1, scond, amax ),
	'scond': scond[ 0 ],
	'amax': amax[ 0 ]
};
console.log( out );

// Using the strided interface:
out = {
	'info': dppequ.strided( 'upper', N, AP, 1, 0, s, 1, 0, scond, amax ),
	'scond': scond[ 0 ],
	'amax': amax[ 0 ]
};
console.log( out );

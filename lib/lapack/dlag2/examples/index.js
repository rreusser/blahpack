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
import dlag2 from './../lib/index.js';

const scale1 = new Float64Array( 1 );
const scale2 = new Float64Array( 1 );
const wr1 = new Float64Array( 1 );
const wr2 = new Float64Array( 1 );
const wi = new Float64Array( 1 );

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
const A = discreteUniform( N * N, -10, 10, opts );
const B = discreteUniform( N * N, -10, 10, opts );

// Using the standard interface:
dlag2( 'row-major', A, N, B, N, 1.0, scale1, scale2, wr1, wr2, wi );
let out = {
	'scale1': scale1[ 0 ],
	'scale2': scale2[ 0 ],
	'wr1': wr1[ 0 ],
	'wr2': wr2[ 0 ],
	'wi': wi[ 0 ]
};
console.log( out );

// Using the strided interface:
dlag2.strided( A, N, 1, 0, B, N, 1, 0, 1.0, scale1, scale2, wr1, wr2, wi );
out = {
	'scale1': scale1[ 0 ],
	'scale2': scale2[ 0 ],
	'wr1': wr1[ 0 ],
	'wr2': wr2[ 0 ],
	'wi': wi[ 0 ]
};
console.log( out );

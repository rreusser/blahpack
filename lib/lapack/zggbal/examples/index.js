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
import zggbal from './../lib/index.js';

const ilo = new Int32Array( 1 );
const ihi = new Int32Array( 1 );

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
let A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
let B = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
const LSCALE = new Float64Array( N );
const RSCALE = new Float64Array( N );
const WORK = new Float64Array( 6 * N );

// Using the standard interface:
let out = {
	'info': zggbal( 'column-major', 'both', N, A, N, B, N, ilo, ihi, LSCALE, 1, RSCALE, 1, WORK ),
	'ilo': ilo[ 0 ],
	'ihi': ihi[ 0 ]
};
console.log( out, LSCALE, RSCALE ); // eslint-disable-line no-console

// Using the strided interface:
A = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
B = new Complex128Array( discreteUniform( 2 * N * N, -10, 10, opts ) );
out = {
	'info': zggbal.strided( 'both', N, A, 1, N, 0, B, 1, N, 0, ilo, ihi, LSCALE, 1, 0, RSCALE, 1, 0, WORK, 1, 0 ),
	'ilo': ilo[ 0 ],
	'ihi': ihi[ 0 ]
};
console.log( out, LSCALE, RSCALE ); // eslint-disable-line no-console

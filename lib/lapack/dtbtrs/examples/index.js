/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dtbtrs from './../lib/index.js';

// Upper triangular band matrix with KD=1, N=3:

// Dense: [3 1 0; 0 4 2; 0 0 5]
const AB = new Float64Array([ 0, 3, 1, 4, 2, 5 ]);
const B = new Float64Array([ 1, 2, 3 ]);

const info = dtbtrs( 'column-major', 'upper', 'no-transpose', 'non-unit', 3, 1, 1, AB, 2, B, 3 );
console.log( 'info:', info ); // eslint-disable-line no-console
console.log( 'x:', B ); // eslint-disable-line no-console

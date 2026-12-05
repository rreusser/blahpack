/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dpbstf from './../lib/index.js';

// 4x4 SPD band matrix with KD=1, upper storage (LDAB=2):
const ab = new Float64Array([
	0.0,
	2.0,   // col 0
	-1.0,
	2.0,   // col 1
	-1.0,
	2.0,   // col 2
	-1.0,
	2.0    // col 3
]);

const info = dpbstf.strided( 'upper', 4, 1, ab, 1, 2, 0 );

console.log( 'info:', info );
console.log( 'S (band storage):', ab );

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
import zpbstf from './../lib/index.js';

// 4x4 HPD band matrix with KD=1, upper storage (LDAB=2):
const ab = new Complex128Array([
	0.0,
	0.0,
	4.0,
	0.0,
	-1.0,
	0.5,
	4.0,
	0.0,
	-1.0,
	0.5,
	4.0,
	0.0,
	-1.0,
	0.5,
	4.0,
	0.0
]);

const info = zpbstf.strided( 'upper', 4, 1, ab, 1, 2, 0 );

console.log( 'info:', info );
console.log( 'S (band storage):', reinterpret( ab, 0 ) );

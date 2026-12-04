/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dpftrf from '../../dpftrf/lib/base.js';
import dpftri from './../lib/index.js';

// 3x3 SPD matrix in RFP format (TRANSR='N', UPLO='L'):
const A = new Float64Array([
	10.0,
	3.0,
	1.0,
	6.0,
	8.0,
	2.0
]);

// Factorize first...
let info = dpftrf( 'no-transpose', 'lower', 3, A, 1, 0 );

console.log( 'dpftrf info:', info ); // eslint-disable-line no-console

// Now compute the inverse...
info = dpftri.strided( 'no-transpose', 'lower', 3, A, 1, 0 );

console.log( 'dpftri info:', info ); // eslint-disable-line no-console
console.log( 'A (inverse in RFP):', A ); // eslint-disable-line no-console

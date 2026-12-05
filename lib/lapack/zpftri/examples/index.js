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
import zpftrf from '../../zpftrf/lib/index.js';
import zpftri from './../lib/index.js';

// 3x3 HPD matrix in RFP format (TRANSR='no-transpose', UPLO='lower'):
const A = new Complex128Array([
	10.0,
	0.0,
	3.0,
	-1.0,
	1.0,
	2.0,
	6.0,
	0.0,
	8.0,
	0.0,
	2.0,
	-1.0
]);

// First, Cholesky-factorize the matrix:
let info = zpftrf( 'no-transpose', 'lower', 3, A, 1 );
console.log( 'zpftrf info:', info ); // eslint-disable-line no-console

// Then, compute the inverse:
info = zpftri( 'no-transpose', 'lower', 3, A, 1 );
console.log( 'zpftri info:', info ); // eslint-disable-line no-console
console.log( 'A (inverse in RFP):', reinterpret( A, 0 ) ); // eslint-disable-line no-console

/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgetf2 from './../lib/index.js';


// 3x3 complex matrix in column-major order:
const A = new Complex128Array([
	2.0,
	1.0,
	4.0,
	2.0,
	8.0,
	3.0,
	1.0,
	0.5,
	3.0,
	1.0,
	7.0,
	2.0,
	1.0,
	0.1,
	3.0,
	0.5,
	9.0,
	1.0
]);
const IPIV = new Int32Array( 3 );

const info = zgetf2( 'column-major', 3, 3, A, 3, IPIV, 1 );

const view = reinterpret( A, 0 );
console.log( 'LU factored matrix: [%s]', view.join( ', ' ) ); // eslint-disable-line no-console
console.log( 'Pivot indices (0-based): [%s]', IPIV.join( ', ' ) ); // eslint-disable-line no-console
console.log( 'Info: %d', info ); // eslint-disable-line no-console

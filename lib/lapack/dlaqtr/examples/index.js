/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaqtr from './../lib/index.js';

// Upper quasi-triangular matrix T (4-by-4, column-major); the leading 3-by-3 block is used:
const scale = new Float64Array( 1 );

const T = new Float64Array([
	2.0, 0.0, 0.0, 0.0,
	1.0, 3.0, 0.0, 0.0,
	3.0, -1.0, 4.0, 0.0,
	0.0, 0.0, 0.0, 0.0
]);

// Second right-hand side (imaginary part); unused in the real case (`lreal = true`):
const b = new Float64Array( 4 );

// Right-hand side on entry; overwritten with the solution on exit:
const x = new Float64Array([ 10.0, 5.0, 8.0, 0.0, 0.0, 0.0, 0.0, 0.0 ]);

const WORK = new Float64Array( 8 );

// Solve T * x = scale * x for the real case (no transpose, real shift w = 0):
const out = dlaqtr( 'column-major', false, true, 3, T, 4, b, 1, 0.0, scale, x, 1, WORK );

console.log( 'info: %d, scale: %d', out, scale[ 0 ] ); // eslint-disable-line no-console
console.log( 'x: [ %s ]', Array.prototype.slice.call( x, 0, 3 ).join( ', ' ) ); // eslint-disable-line no-console

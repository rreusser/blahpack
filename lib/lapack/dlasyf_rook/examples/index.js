/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlasyfRook from './../lib/index.js';

// 2x2 symmetric matrix [[4, 1], [1, 3]] in column-major order:
const kb = new Int32Array( 1 );

const A = new Float64Array( [ 4.0, 1.0, 1.0, 3.0 ] );
const IPIV = new Int32Array( 2 );
const W = new Float64Array( 4 );

// Factor up to nb=2 columns of the lower triangle using bounded Bunch-Kaufman:
const result = {
	'info': dlasyfRook( 'column-major', 'lower', 2, 2, kb, A, 2, IPIV, 1, W, 2 ),
	'kb': kb[ 0 ]
};
console.log( result );
console.log( A );
console.log( IPIV );

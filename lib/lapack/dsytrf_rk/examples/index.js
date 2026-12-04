/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsytrfrk from './../lib/index.js';

// Build a 4x4 symmetric positive-definite matrix (lower triangle, column-major):

// A = [ 4 2 1 0 ;

//       2 5 2 1 ;

//       1 2 6 3 ;

//       0 1 3 8 ]
const A = new Float64Array( [ 4, 2, 1, 0, 0, 5, 2, 1, 0, 0, 6, 3, 0, 0, 0, 8 ] );
const e = new Float64Array( 4 );
const IPIV = new Int32Array( 4 );

const info = dsytrfrk( 'column-major', 'lower', 4, A, 4, e, 1, IPIV, 1, null );

console.log( 'info = ' + info ); // eslint-disable-line no-console
console.log( 'L/D = ' + A.toString() ); // eslint-disable-line no-console
console.log( 'e   = ' + e.toString() ); // eslint-disable-line no-console
console.log( 'IPIV = ' + IPIV.toString() ); // eslint-disable-line no-console

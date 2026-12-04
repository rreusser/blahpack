/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsytrf from './../lib/index.js';

const N = 3;

// Symmetric indefinite matrix:
let A = new Float64Array( [ 1.0, 2.0, 3.0, 2.0, -4.0, 5.0, 3.0, 5.0, 6.0 ] );
let IPIV = new Int32Array( N );

// Using the standard interface:
let info = dsytrf( 'row-major', 'upper', N, A, N, IPIV, 1, null );
console.log( info ); // eslint-disable-line no-console
console.log( A ); // eslint-disable-line no-console
console.log( IPIV ); // eslint-disable-line no-console

// Using the strided interface:
A = new Float64Array( [ 1.0, 2.0, 3.0, 2.0, -4.0, 5.0, 3.0, 5.0, 6.0 ] );
IPIV = new Int32Array( N );
info = dsytrf.strided( 'upper', N, A, N, 1, 0, IPIV, 1, 0, new Float64Array( Math.max( 1, N * 64 ) ), 1, 0 );
console.log( info ); // eslint-disable-line no-console
console.log( A ); // eslint-disable-line no-console
console.log( IPIV ); // eslint-disable-line no-console

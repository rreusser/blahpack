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
import zlaqr0 from './../lib/index.js';

/**
* Sets a column-major N-by-N matrix to the identity.
*
* @private
* @param {Float64Array} v - matrix elements (real view)
* @param {PositiveInteger} k - number of real values per element
*/
function setIdentity( v, k ) {
	let i;
	for ( i = 0; i < N; i++ ) {
		v[ k * ( ( i * N ) + i ) ] = 1.0;
	}
}

const N = 4;

// 4-by-4 upper Hessenberg matrix (column-major):
let H = new Complex128Array( [ 4.0, 1.0, 1.0, 0.5, 0.0, 0.0, 0.0, 0.0, 3.0, -1.0, 2.0, 0.0, 1.0, 1.0, 0.0, 0.0, 2.0, 0.5, 1.0, -1.0, 3.0, 0.0, 2.0, 0.5, 1.0, 0.0, 2.0, 1.0, 1.0, -0.5, 1.0, 1.0 ] );
let Z = new Complex128Array( N * N );
let w = new Complex128Array( N );
let WORK = new Complex128Array( N );
setIdentity( reinterpret( Z, 0 ), 2 );

// Using the standard interface (Schur form and Schur vectors):
let info = zlaqr0( 'column-major', true, true, N, 0, N - 1, H, N, w, 1, 0, N - 1, Z, N, WORK );
console.log( info );
console.log( reinterpret( w, 0 ) );

// Using the strided interface:
H = new Complex128Array( [ 4.0, 1.0, 1.0, 0.5, 0.0, 0.0, 0.0, 0.0, 3.0, -1.0, 2.0, 0.0, 1.0, 1.0, 0.0, 0.0, 2.0, 0.5, 1.0, -1.0, 3.0, 0.0, 2.0, 0.5, 1.0, 0.0, 2.0, 1.0, 1.0, -0.5, 1.0, 1.0 ] );
Z = new Complex128Array( N * N );
w = new Complex128Array( N );
WORK = new Complex128Array( N );
setIdentity( reinterpret( Z, 0 ), 2 );
info = zlaqr0.strided( true, true, N, 0, N - 1, H, 1, N, 0, w, 1, 0, 0, N - 1, Z, 1, N, 0, WORK, 1, 0 );
console.log( info );
console.log( reinterpret( w, 0 ) );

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
import zlaqr3 from './../lib/index.js';

/**
* Sets a column-major N-by-N matrix to the identity.
*
* @private
* @param {Float64Array} v - matrix elements (real view)
* @param {PositiveInteger} N - matrix order
* @param {PositiveInteger} k - number of real values per element
*/
function setIdentity( v, N, k ) {
	let i;
	for ( i = 0; i < N; i++ ) {
		v[ k * ( ( i * N ) + i ) ] = 1.0;
	}
}

const N = 6;
const NW = 3;
const ns = new Int32Array( 1 );
const nd = new Int32Array( 1 );

let H;
let Z;
let SH;
let V;
let T;
let WV;
let WORK;

// 6-by-6 upper Hessenberg matrix (column-major); deflation window of NW rows:
H = new Complex128Array( [ 6.3, -1.9, 0.2, 1.9, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.9, 0.8, 3.1, -0.5, -2.7, 1.1, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.3, 1.1, -1.4, -1.1, 6.5, 1.9, 2.8, 1.2, 0.0, 0.0, 0.0, 0.0, 2.5, 1.0, -2.2, 0.1, -1.2, -1.9, -0.7999999999999998, -0.9, -1.9, 0.8, 0.0, 0.0, 3.7, -0.2, 3.5, 2.0, 3.6, -0.5, -2.2, -1.1, -0.3999999999999999, -1.2, 1.0, 1.6, 2.7, -0.1, 1.2, 1.2, -3.3, 0.6, 3.3, 1.1, 2.0, -0.1, -1.6, 1.2 ] );
Z = new Complex128Array( N * N );
setIdentity( reinterpret( Z, 0 ), N, 2 );
SH = new Complex128Array( N );
V = new Complex128Array( NW * NW );
T = new Complex128Array( NW * NW );
WV = new Complex128Array( N * NW );
WORK = new Complex128Array( 2 * N * N );

// Using the standard interface:
zlaqr3( 'column-major', true, true, N, 0, N - 1, NW, H, N, 0, N - 1, Z, N, ns, nd, SH, 1, V, NW, NW, T, NW, N, WV, N, WORK );
console.log( 'ns = %d, nd = %d', ns[ 0 ], nd[ 0 ] );
console.log( reinterpret( SH, 0 ) );

// Using the strided interface:
H = new Complex128Array( [ 6.3, -1.9, 0.2, 1.9, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.9, 0.8, 3.1, -0.5, -2.7, 1.1, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.3, 1.1, -1.4, -1.1, 6.5, 1.9, 2.8, 1.2, 0.0, 0.0, 0.0, 0.0, 2.5, 1.0, -2.2, 0.1, -1.2, -1.9, -0.7999999999999998, -0.9, -1.9, 0.8, 0.0, 0.0, 3.7, -0.2, 3.5, 2.0, 3.6, -0.5, -2.2, -1.1, -0.3999999999999999, -1.2, 1.0, 1.6, 2.7, -0.1, 1.2, 1.2, -3.3, 0.6, 3.3, 1.1, 2.0, -0.1, -1.6, 1.2 ] );
Z = new Complex128Array( N * N );
setIdentity( reinterpret( Z, 0 ), N, 2 );
SH = new Complex128Array( N );
V = new Complex128Array( NW * NW );
T = new Complex128Array( NW * NW );
WV = new Complex128Array( N * NW );
WORK = new Complex128Array( 2 * N * N );
zlaqr3.strided( true, true, N, 0, N - 1, NW, H, 1, N, 0, 0, N - 1, Z, 1, N, 0, ns, nd, SH, 1, 0, V, 1, NW, 0, NW, T, 1, NW, 0, N, WV, 1, N, 0, WORK, 1, 0 );
console.log( 'ns = %d, nd = %d', ns[ 0 ], nd[ 0 ] );
console.log( reinterpret( SH, 0 ) );

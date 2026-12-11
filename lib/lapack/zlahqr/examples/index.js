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
import zlahqr from './../lib/index.js';

const N = 3;

/**
* Returns a 3x3 complex upper Hessenberg matrix (column-major).
*
* @private
* @returns {Complex128Array} matrix
*/
function hessenberg() {
	return new Complex128Array([
		1.0, 1.0, 4.0, 0.0, 0.0, 0.0,
		2.0, -1.0, 5.0, 2.0, 7.0, 0.0,
		3.0, 0.0, 6.0, -1.0, 8.0, 1.0
	]);
}

/**
* Returns a 3x3 complex identity matrix.
*
* @private
* @returns {Complex128Array} matrix
*/
function identity() {
	return new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] );
}

const W = new Complex128Array( N );

// Using the standard interface (ilo, ihi, iloz and ihiz are 0-based):
let H = hessenberg();
let Z = identity();
let info = zlahqr( 'column-major', true, true, N, 0, N - 1, H, N, W, 1, 0, N - 1, Z, N );
console.log( 'info = %d', info );
console.log( reinterpret( W, 0 ) );

// Using the strided interface:
H = hessenberg();
Z = identity();
info = zlahqr.strided( true, true, N, 0, N - 1, H, 1, N, 0, W, 1, 0, 0, N - 1, Z, 1, N, 0 );
console.log( 'info = %d', info );
console.log( reinterpret( W, 0 ) );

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
import zhpevx from './../lib/index.js';

// 3x3 Hermitian [[3,1-i,0],[1+i,2,1-i],[0,1+i,1]] upper packed:
const m = new Int32Array( 1 );

const N = 3;
const AP = new Complex128Array([
	3,
	0,
	1,
	-1,
	2,
	0,
	0,
	0,
	1,
	-1,
	1,
	0
]);
const w = new Float64Array( N );
const Z = new Complex128Array( N * N );
const WORK = new Complex128Array( 2 * N );
const RWORK = new Float64Array( 7 * N );
const IWORK = new Int32Array( 5 * N );
const IFAIL = new Int32Array( N );

zhpevx.strided( 'compute-vectors', 'all', 'upper', N, AP, 1, 0, 0, 0, 0, 0, 0, m, w, 1, 0, Z, 1, N, 0, WORK, 1, 0, RWORK, 1, 0, IWORK, 1, 0, IFAIL, 1, 0 ); // eslint-disable-line max-len

console.log( 'Number of eigenvalues found: %d', m[ 0 ] );
console.log( 'Eigenvalues:', w );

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
import zgges from './../lib/index.js';

// 3x3 complex diagonal matrices (interleaved re/im, column-major):
const sdim = new Int32Array( 1 );

const Adata = new Float64Array([
	1,
	1,
	0,
	0,
	0,
	0,
	0,
	0,
	2,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	3,
	-1
]);
const Bdata = new Float64Array([
	1,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	1,
	0,
	0,
	0,
	0,
	0,
	0,
	0,
	1,
	0
]);
let A = new Complex128Array( Adata.slice() );
let B = new Complex128Array( Bdata.slice() );
let ALPHA = new Complex128Array( 3 );
let BETA = new Complex128Array( 3 );
let VSL = new Complex128Array( 9 );
let VSR = new Complex128Array( 9 );
let result;

/**
* Dummy selection function that selects no eigenvalues.
*
* @private
* @returns {boolean} false
*/
function noop() {
	return false;
}

// Using the standard interface:
result = zgges( 'column-major', 'compute-vectors', 'compute-vectors', 'none', noop, 3, A, 3, B, 3, sdim, ALPHA, 1, BETA, 1, VSL, 3, VSR, 3, null, null, null ); // eslint-disable-line max-len
console.log( 'info:', result ); // eslint-disable-line no-console
console.log( 'sdim:', sdim[ 0 ] ); // eslint-disable-line no-console

// Using the strided interface:
A = new Complex128Array( Adata.slice() );
B = new Complex128Array( Bdata.slice() );
ALPHA = new Complex128Array( 3 );
BETA = new Complex128Array( 3 );
VSL = new Complex128Array( 9 );
VSR = new Complex128Array( 9 );

// Caller-provided workspaces at the minimum (2*N complex, 8*N real, N logical):
const WORK = new Complex128Array( 6 );
const RWORK = new Float64Array( 24 );
const BWORK = new Uint8Array( 3 );
result = zgges.strided( 'compute-vectors', 'compute-vectors', 'none', noop, 3, A, 1, 3, 0, B, 1, 3, 0, sdim, ALPHA, 1, 0, BETA, 1, 0, VSL, 1, 3, 0, VSR, 1, 3, 0, WORK, 1, 0, RWORK, 1, 0, BWORK, 1, 0 ); // eslint-disable-line max-len
console.log( 'info:', result ); // eslint-disable-line no-console
console.log( 'sdim:', sdim[ 0 ] ); // eslint-disable-line no-console

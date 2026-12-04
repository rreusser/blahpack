/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgges from './../lib/index.js';

// 3x3 matrices (column-major):
const sdim = new Int32Array( 1 );

const A = new Float64Array( [ 1, 4, 7, 2, 5, 8, 3, 6, 10 ] );
const B = new Float64Array( [ 1, 0, 0, 0, 2, 0, 0, 0, 3 ] );
const ALPHAR = new Float64Array( 3 );
const ALPHAI = new Float64Array( 3 );
const BETA = new Float64Array( 3 );
const VSL = new Float64Array( 9 );
const VSR = new Float64Array( 9 );

/**
* Dummy selection function that selects no eigenvalues.
*
* @private
* @returns {boolean} false
*/
function noop() {
	return false;
}

const result = dgges( 'column-major', 'compute-vectors', 'compute-vectors', 'none', noop, 3, A, 3, B, 3, sdim, ALPHAR, 1, ALPHAI, 1, BETA, 1, VSL, 3, VSR, 3, null, null ); // eslint-disable-line max-len

console.log( 'info:', result ); // eslint-disable-line no-console
console.log( 'sdim:', sdim[ 0 ] ); // eslint-disable-line no-console
console.log( 'alphar:', ALPHAR ); // eslint-disable-line no-console
console.log( 'alphai:', ALPHAI ); // eslint-disable-line no-console
console.log( 'beta:', BETA ); // eslint-disable-line no-console

/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dtrsna from './../lib/index.js';

// Upper (quasi-)triangular Schur factor T = diag( 1, 2, 3 ) (column-major):
const m = new Int32Array( 1 );

const N = 3;
const T = new Float64Array([ 1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 3.0 ]);

// Left/right eigenvectors of a diagonal T are the identity columns:
const VL = new Float64Array([ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 ]);
const VR = new Float64Array([ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 ]);

const SELECT = new Uint8Array( N ); // unused when howmny = 'all'
const s = new Float64Array( N );    // reciprocal eigenvalue condition numbers
const SEP = new Float64Array( N );
const WORK = new Float64Array( N * ( N + 6 ) );
const IWORK = new Int32Array( 2 * N );

// Reciprocal condition numbers of the eigenvalues (all 1 for a normal matrix):
const out = dtrsna( 'column-major', 'eigenvalues', 'all', SELECT, 1, N, T, N, VL, N, VR, N, s, 1, SEP, 1, N, m, WORK, N, IWORK );

console.log( 'info: %d, m: %d', out, m[ 0 ] ); // eslint-disable-line no-console
console.log( 's: [ %s ]', Array.prototype.slice.call( s, 0, N ).join( ', ' ) ); // eslint-disable-line no-console

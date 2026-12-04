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
import { reinterpret } from '../../../util.js';
import ztgevc from './../lib/index.js';

const N = 3;

// S: upper triangular (column-major):
const S = new Complex128Array( [ 1.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.3, 0.1, 2.0, -1.0, 0.0, 0.0, 0.2, 0.0, 0.4, -0.2, 3.0, 0.0 ] );

// P: upper triangular with a real diagonal (column-major):
const P = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.1, 0.0, 1.0, 0.0, 0.0, 0.0, 0.05, 0.1, 0.1, 0.0, 1.0, 0.0 ] );

const SELECT = new Uint8Array( N );
const M = new Int32Array( 1 );
const WORK = new Complex128Array( 2 * N );
const RWORK = new Float64Array( 2 * N );

// Using the standard interface:
let VL = new Complex128Array( N * N );
let VR = new Complex128Array( N * N );
let info = ztgevc( 'column-major', 'both', 'all', SELECT, 1, N, S, N, P, N, VL, N, VR, N, N, M, WORK, RWORK );
console.log( info ); // eslint-disable-line no-console
console.log( reinterpret( VR, 0 ) ); // eslint-disable-line no-console

// Using the strided interface:
VL = new Complex128Array( N * N );
VR = new Complex128Array( N * N );
info = ztgevc.strided( 'both', 'all', SELECT, 1, 0, N, S, 1, N, 0, P, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, M, WORK, 1, 0, RWORK, 1, 0 );
console.log( info ); // eslint-disable-line no-console
console.log( reinterpret( VR, 0 ) ); // eslint-disable-line no-console

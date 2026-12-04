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
import discreteUniform from '@stdlib/random/array/discrete-uniform/lib/index.js';
import zgelss from './../lib/index.js';
import { computeMinWorkSize } from './../lib/base.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const M = 4;
const N = 3;
const nrhs = 2;

// B is max(M,N)-by-nrhs (column-major, leading dimension M):
let A = new Complex128Array( discreteUniform( 2 * M * N, -10, 10, opts ) );
let B = new Complex128Array( discreteUniform( 2 * M * nrhs, -10, 10, opts ) );
const S = new Float64Array( Math.min( M, N ) );
const rank = new Int32Array( 1 );

// Using the standard interface (workspaces allocated internally):
let out = zgelss( 'column-major', M, N, nrhs, A, M, B, M, S, 1, -1.0, rank, null, null );
console.log( out, rank[ 0 ], S );

// Using the strided interface with caller-owned workspaces:
A = new Complex128Array( discreteUniform( 2 * M * N, -10, 10, opts ) );
B = new Complex128Array( discreteUniform( 2 * M * nrhs, -10, 10, opts ) );
const WORK = new Complex128Array( computeMinWorkSize( M, N, nrhs ) );
const RWORK = new Float64Array( 5 * Math.min( M, N ) );
out = zgelss.strided( M, N, nrhs, A, 1, M, 0, B, 1, M, 0, S, 1, 0, -1.0, rank, WORK, 1, 0, RWORK, 1, 0 );
console.log( out, rank[ 0 ], S );

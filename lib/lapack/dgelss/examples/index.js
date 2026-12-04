/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import discreteUniform from '@stdlib/random/array/discrete-uniform/lib/index.js';
import dgelss from './../lib/index.js';

/** @type {{ dtype: 'float64' }} */
const opts = {
	'dtype': 'float64'
};
const N = 3;
let A = discreteUniform( N * N, -10, 10, opts );
let B = discreteUniform( N * N, -10, 10, opts );
const S = new Float64Array( N );
const rank = new Int32Array( 1 );
const WORK = new Float64Array( ( 3 * N ) + ( N * 32 ) );

// Using the standard interface:
let out = dgelss( 'row-major', N, N, N, A, N, B, N, S, 1, -1.0, rank, null );
console.log( rank[ 0 ] );
console.log( out );

// Using the strided interface:
A = discreteUniform( N * N, -10, 10, opts );
B = discreteUniform( N * N, -10, 10, opts );
out = dgelss.strided( N, N, N, A, N, 1, 0, B, N, 1, 0, S, 1, 0, -1.0, rank, WORK, 1, 0 );
console.log( rank[ 0 ] );
console.log( out );

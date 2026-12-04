/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsbev from './../lib/index.js';

// 4x4 symmetric tridiagonal matrix (KD=1), lower band storage:
//   4  1  0  0
//   1  5  2  0
//   0  2  6  3
//   0  0  3  7
const AB = new Float64Array( [
	4.0, 1.0, // col 1: diagonal, subdiag
	5.0, 2.0, // col 2
	6.0, 3.0, // col 3
	7.0, 0.0  // col 4
] );
const W = new Float64Array( 4 );
const Z = new Float64Array( 16 );
const WORK = new Float64Array( 10 );

const info = dsbev( 'column-major', 'compute-vectors', 'lower', 4, 1, AB, 2, W, 1, Z, 4, WORK );

console.log( 'info:', info );
console.log( 'Eigenvalues (W):', W );
console.log( 'Eigenvectors (Z):', Z );

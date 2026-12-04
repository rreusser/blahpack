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
import zlamtsqr from './../lib/index.js';

// Apply Q^H * C with a single-block compact-WY representation (MB > M defers to zgemqrt). A and T must come from a prior zlatsqr factorization; this example uses zero matrices and only demonstrates the calling convention.
const M = 3;
const N = 2;
const K = 2;
const MB = 8;
const NB = 1;

const A = new Complex128Array( M * K );
const T = new Complex128Array( NB * K );
const C = new Complex128Array( M * N );
const WORK = new Complex128Array( N * NB );

const info = zlamtsqr( 'column-major', 'left', 'conjugate-transpose', M, N, K, MB, NB, A, M, T, NB, C, M, WORK );
console.log( 'info=' + info ); // eslint-disable-line no-console
console.log( C ); // eslint-disable-line no-console

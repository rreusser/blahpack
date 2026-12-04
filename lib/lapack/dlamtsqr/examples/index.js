/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlatsqr from './../../dlatsqr/lib/index.js';
import dlamtsqr from './../lib/index.js';

// Build a tall 6-by-2 matrix and factor it with TSQR (row block size MB=3).
const M = 6;
const K = 2;
const MB = 3;
const NB = 2;

const A = new Float64Array( [ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5 ] ); // eslint-disable-line max-len
// T is NB-by-(K*number_of_row_blocks), with ceil((M-K)/(MB-K)) = 4 row blocks:
const T = new Float64Array( NB * K * 4 );
const WORK = new Float64Array( NB * K );
const C = new Float64Array( M );

dlatsqr.strided( M, K, MB, NB, A, 1, M, 0, T, 1, NB, 0, WORK, 1, 0 );

// Apply Q from the left to a 6-by-1 vector e1.
C[ 0 ] = 1.0;
dlamtsqr.strided( 'left', 'no-transpose', M, 1, K, MB, NB, A, 1, M, 0, T, 1, NB, 0, C, 1, M, 0, WORK, 1, 0 ); // eslint-disable-line max-len
console.log( C ); // eslint-disable-line no-console

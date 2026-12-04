/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgeqr2p from './../lib/index.js';

// Column-major 3-by-2 matrix A:
const A = new Float64Array( [ 1.0, 3.0, 5.0, 2.0, 4.0, 6.0 ] );
const TAU = new Float64Array( 2 );
const WORK = new Float64Array( 2 );

const info = dgeqr2p( 'column-major', 3, 2, A, 3, TAU, 1, WORK );
console.log( 'INFO: ' + info );
console.log( 'R diagonal: ' + A[ 0 ] + ', ' + A[ 4 ] );
console.log( 'TAU: ' + TAU[ 0 ] + ', ' + TAU[ 1 ] );

/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaswp from './../lib/index.js';

// 3x3 matrix (row-major) whose rows are [ 1, 2, 3 ], [ 4, 5, 6 ], [ 7, 8, 9 ]:
const N = 3;
const A = new Float64Array( [ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0 ] );

// Row interchanges (0-based): swap rows 0 and 2, then rows 1 and 2:
const IPIV = new Int32Array( [ 2, 2, 2 ] );

// Using the standard interface (apply the interchanges to rows 0 through 2):
dlaswp( 'row-major', N, A, N, 0, 2, 1, IPIV, 1 );
console.log( A ); // eslint-disable-line no-console

// Using the strided interface (apply the interchanges in reverse order, restoring `A`):
dlaswp.strided( N, A, N, 1, 0, 0, 2, -1, IPIV, 1, 0 );
console.log( A ); // eslint-disable-line no-console

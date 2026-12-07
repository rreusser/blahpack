/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zlaswp from './../lib/index.js';

// 3x3 complex matrix (row-major, interleaved real and imaginary parts) whose rows are [ 1+1i, 2, 3-1i ], [ 4+2i, 5, 6+1i ], [ 7-2i, 8, 9+3i ]:
const N = 3;
const A = new Complex128Array( [ 1.0, 1.0, 2.0, 0.0, 3.0, -1.0, 4.0, 2.0, 5.0, 0.0, 6.0, 1.0, 7.0, -2.0, 8.0, 0.0, 9.0, 3.0 ] );

// Row interchanges (0-based): swap rows 0 and 2, then rows 1 and 2:
const IPIV = new Int32Array( [ 2, 2, 2 ] );

// Using the standard interface (apply the interchanges to rows 0 through 2):
zlaswp( 'row-major', N, A, N, 0, 2, 1, IPIV, 1 );
console.log( A ); // eslint-disable-line no-console

// Using the strided interface (apply the interchanges in reverse order, restoring `A`):
zlaswp.strided( N, A, N, 1, 0, 0, 2, -1, IPIV, 1, 0 );
console.log( A ); // eslint-disable-line no-console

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
import zsytrfAa from './../lib/index.js';

// 4x4 complex symmetric matrix (column-major lower-triangular layout):
const A = new Complex128Array( 16 );
const IPIV = new Int32Array( 4 );

A.set( [ 4, 0.1 ], 0 );
A.set( [ 2, -0.2 ], 1 );
A.set( [ 1, 0.3 ], 2 );
A.set( [ 5, -0.1 ], 5 );
A.set( [ 2, 0.4 ], 6 );
A.set( [ 1, 0.0 ], 7 );
A.set( [ 6, 0.2 ], 10 );
A.set( [ 3, -0.3 ], 11 );
A.set( [ 8, 0.1 ], 15 );

const info = zsytrfAa( 'column-major', 'lower', 4, A, 4, IPIV, 1, null );

console.log( 'info: %d', info ); // eslint-disable-line no-console
console.log( 'IPIV: %s', IPIV ); // eslint-disable-line no-console

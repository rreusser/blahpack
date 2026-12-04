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
import { reinterpret } from '../../../util.js';
import zsytrfRook from './../lib/index.js';

let IPIV = new Int32Array( 4 );

// 4x4 complex symmetric indefinite matrix (column-major, lower triangle):
let A = new Complex128Array( [ 0.0, 0.0, 1.0, 0.0, 2.0, 0.0, 3.0, 0.0, 0.0, 0.0, 0.0, 0.0, 4.0, 0.0, 5.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 ] );

// Using the standard interface:
let out = zsytrfRook( 'column-major', 'lower', 4, A, 4, IPIV, 1, null );
console.log( out ); // eslint-disable-line no-console
console.log( reinterpret( A, 0 ) ); // eslint-disable-line no-console
console.log( IPIV ); // eslint-disable-line no-console

// Using the strided interface (a workspace is required only on the blocked path, N > 64):
IPIV = new Int32Array( 4 );
A = new Complex128Array( [ 0.0, 0.0, 1.0, 0.0, 2.0, 0.0, 3.0, 0.0, 0.0, 0.0, 0.0, 0.0, 4.0, 0.0, 5.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 ] );
out = zsytrfRook.strided( 'lower', 4, A, 1, 4, 0, IPIV, 1, 0, new Complex128Array( 1 ), 1, 0 );
console.log( out ); // eslint-disable-line no-console
console.log( reinterpret( A, 0 ) ); // eslint-disable-line no-console
console.log( IPIV ); // eslint-disable-line no-console

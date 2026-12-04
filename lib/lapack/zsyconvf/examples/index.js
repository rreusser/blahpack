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
import zsyconvf from './../lib/index.js';

const N = 3;
const A = new Complex128Array( N * N );
const E = new Complex128Array( N );
const IPIV = new Int32Array( [ 0, 1, 2 ] );

// Using the standard interface:
let out = zsyconvf( 'column-major', 'upper', 'convert', N, A, N, E, 1, IPIV, 1 );
console.log( out ); // eslint-disable-line no-console

// Using the strided interface:
out = zsyconvf.strided( 'upper', 'convert', N, A, 1, N, 0, E, 1, 0, IPIV, 1, 0 );
console.log( out ); // eslint-disable-line no-console

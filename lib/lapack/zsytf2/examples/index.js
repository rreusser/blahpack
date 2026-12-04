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
import { reinterpret } from '../../../util.js';
import zsytf2 from './../lib/index.js';

const N = 3;

// Complex symmetric indefinite matrix:
let A = new Complex128Array( [ 1.0, 1.0, 2.0, 0.0, 3.0, 0.0, 2.0, 0.0, -4.0, 0.0, 5.0, -1.0, 3.0, 0.0, 5.0, -1.0, 6.0, 0.0 ] );
let IPIV = new Int32Array( N );

// Using the standard interface:
let info = zsytf2( 'row-major', 'upper', N, A, N, IPIV, 1 );
console.log( info ); // eslint-disable-line no-console
console.log( reinterpret( A, 0 ) ); // eslint-disable-line no-console
console.log( IPIV ); // eslint-disable-line no-console

// Using the strided interface:
A = new Complex128Array( [ 1.0, 1.0, 2.0, 0.0, 3.0, 0.0, 2.0, 0.0, -4.0, 0.0, 5.0, -1.0, 3.0, 0.0, 5.0, -1.0, 6.0, 0.0 ] );
IPIV = new Int32Array( N );
info = zsytf2.strided( 'upper', N, A, N, 1, 0, IPIV, 1, 0 );
console.log( info ); // eslint-disable-line no-console
console.log( reinterpret( A, 0 ) ); // eslint-disable-line no-console
console.log( IPIV ); // eslint-disable-line no-console

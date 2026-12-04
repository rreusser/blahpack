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
import zlanhe from './../../zlanhe/lib/index.js';
import zhetrf from './../../zhetrf/lib/index.js';
import zhecon from './../lib/index.js';

// 3x3 Hermitian matrix A (column-major):
const N = 3;
const A = new Complex128Array( [ 4.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, -1.0, 5.0, 0.0, 0.0, -2.0, 0.0, 0.0, 0.0, 2.0, 6.0, 0.0 ] ); // eslint-disable-line max-len
const IPIV = new Int32Array( N );

// Compute the 1-norm of A, then its Bunch-Kaufman factorization:
const anorm = zlanhe( 'column-major', 'one-norm', 'upper', N, A, N, new Float64Array( N ) );
zhetrf( 'column-major', 'upper', N, A, N, IPIV, 1, null );

const rcond = new Float64Array( 1 );
const WORK = new Complex128Array( 2 * N );

// Using the standard interface:
let info = zhecon( 'column-major', 'upper', N, A, N, IPIV, 1, anorm, rcond, WORK );
console.log( 'info:', info, 'rcond:', rcond[ 0 ] );

// Using the strided interface:
info = zhecon.strided( 'upper', N, A, 1, N, 0, IPIV, 1, 0, anorm, rcond, WORK, 1, 0 );
console.log( 'info:', info, 'rcond:', rcond[ 0 ] );

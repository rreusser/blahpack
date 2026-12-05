/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsycon3 from './../lib/index.js';

// 3x3 diagonal "factorization" with 1x1 pivots; D = diag(4, 4, 4), e = 0.
const A = new Float64Array( [ 4.0, 0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 0.0, 4.0 ] );
const e = new Float64Array( [ 0.0, 0.0, 0.0 ] );
const IPIV = new Int32Array( [ 0, 1, 2 ] );
const work = new Float64Array( 6 );
const iwork = new Int32Array( 3 );
const rcond = new Float64Array( 1 );

dsycon3( 'column-major', 'upper', 3, A, 3, e, 1, IPIV, 1, 4.0, rcond, work, iwork );
console.log( rcond[ 0 ] ); // => 1 // eslint-disable-line no-console

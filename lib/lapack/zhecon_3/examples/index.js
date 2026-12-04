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
import zhecon3 from './../lib/index.js';

const A = new Complex128Array( [ 4.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 4.0, 0.0 ] );
const e = new Complex128Array( 3 );
const IPIV = new Int32Array( [ 0, 1, 2 ] );
const work = new Complex128Array( 6 );
const rcond = new Float64Array( 1 );

zhecon3( 'column-major', 'upper', 3, A, 3, e, 1, IPIV, 1, 4.0, rcond, work );
console.log( rcond[ 0 ] ); // => 1 // eslint-disable-line no-console

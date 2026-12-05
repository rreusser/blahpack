/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgeqrfp from './../lib/index.js';

const A = new Float64Array( [ 2.0, 1.0, 3.0, 1.0, 4.0, 2.0, 3.0, 2.0, 5.0 ] );
const TAU = new Float64Array( 3 );
const WORK = new Float64Array( 3 * 32 );

const info = dgeqrfp( 'column-major', 3, 3, A, 3, TAU, 1, WORK );
console.log( 'info = %d', info ); // eslint-disable-line no-console
console.log( A ); // eslint-disable-line no-console
console.log( TAU ); // eslint-disable-line no-console

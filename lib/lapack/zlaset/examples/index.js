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
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlaset from './../lib/index.js';

const N = 3;
const A = new Complex128Array( N * N );
const alpha = new Complex128( 2.0, -1.0 ); // off-diagonal value
const beta = new Complex128( 1.0, 0.0 ); // diagonal value

// Using the standard interface (set the strictly upper triangle to alpha and the diagonal to beta):
zlaset( 'row-major', 'upper', N, N, alpha, beta, A, N );
console.log( reinterpret( A, 0 ) ); // eslint-disable-line no-console

// Using the strided interface (set the full matrix):
zlaset.strided( 'all', N, N, alpha, beta, A, N, 1, 0 );
console.log( reinterpret( A, 0 ) ); // eslint-disable-line no-console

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
import zhetri2x from './../lib/index.js';

// Trivial 1x1 Hermitian inversion: inv([0.5+0i]) = [2+0i].
const N = 1;
const LDA = 1;
const nb = 2;
const ldwork = N + nb + 1;

const A = new Complex128Array( [ 0.5, 0.0 ] );
const IPIV = new Int32Array( [ 0 ] );
const WORK = new Complex128Array( ldwork * ( nb + 3 ) );

const info = zhetri2x( 'column-major', 'lower', N, A, LDA, IPIV, 1, WORK, nb );
console.log( 'info = ' + info ); // eslint-disable-line no-console
const Av = reinterpret( A, 0 );
console.log( 'inv(A) = ' + Av[ 0 ] + ' + ' + Av[ 1 ] + 'i' ); // eslint-disable-line no-console

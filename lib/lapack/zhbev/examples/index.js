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
import zhbev from './../lib/index.js';

// 4x4 Hermitian tridiagonal (KD=1), lower band, column-major:
const RWORK = new Float64Array( 10 );
const WORK = new Complex128Array( 4 );
const AB = new Complex128Array( 2 * 4 );
const ABv = reinterpret( AB, 0 );
const W = new Float64Array( 4 );
const Z = new Complex128Array( 16 );

// Col 1: diag=4, subdiag=(1+i)
ABv[ 0 ] = 4.0;
ABv[ 2 ] = 1.0;
ABv[ 3 ] = 1.0;

// Col 2: diag=5, subdiag=(2-i)
ABv[ 4 ] = 5.0;
ABv[ 6 ] = 2.0;
ABv[ 7 ] = -1.0;

// Col 3: diag=6, subdiag=(3+i)
ABv[ 8 ] = 6.0;
ABv[ 10 ] = 3.0;
ABv[ 11 ] = 1.0;

// Col 4: diag=7
ABv[ 12 ] = 7.0;

const info = zhbev( 'column-major', 'compute-vectors', 'lower', 4, 1, AB, 2, W, 1, Z, 4, WORK, RWORK ); // eslint-disable-line max-len

console.log( 'info:', info );       // eslint-disable-line no-console
console.log( 'Eigenvalues:', W );   // eslint-disable-line no-console

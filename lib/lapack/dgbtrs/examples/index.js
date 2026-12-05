/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgbtrf from './../../dgbtrf/lib/index.js';
import dgbtrs from './../lib/index.js';

// 4x4 tridiagonal matrix (kl=ku=1) in column-major band storage with LDAB = 2*kl+ku+1 = 4:
const N = 4;
const kl = 1;
const ku = 1;
const LDAB = 4;

// Factor A with dgbtrf, then solve A*x = b with b = A*[1,1,1,1]^T:
const AB = new Float64Array( [
	0.0, 0.0, 4.0, -1.0,
	0.0, -1.0, 4.0, -1.0,
	0.0, -1.0, 4.0, -1.0,
	0.0, -1.0, 4.0, 0.0
] );
const IPIV = new Int32Array( N );
dgbtrf( 'column-major', N, N, kl, ku, AB, LDAB, IPIV, 1 );

// Using the standard interface:
let B = new Float64Array( [ 3.0, 2.0, 2.0, 3.0 ] );
let info = dgbtrs( 'column-major', 'no-transpose', N, kl, ku, 1, AB, LDAB, IPIV, 1, B, N );
console.log( info, B ); // eslint-disable-line no-console

// Using the strided interface:
B = new Float64Array( [ 3.0, 2.0, 2.0, 3.0 ] );
info = dgbtrs.strided( 'no-transpose', N, kl, ku, 1, AB, 1, LDAB, 0, IPIV, 1, 0, B, 1, N, 0 );
console.log( info, B ); // eslint-disable-line no-console

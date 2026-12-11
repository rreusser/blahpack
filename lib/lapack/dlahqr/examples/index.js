/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlahqr from './../lib/index.js';

const N = 3;

// Upper Hessenberg matrix H (column-major) and Z = I:
let H = new Float64Array( [ 1.0, 4.0, 0.0, 2.0, 5.0, 7.0, 3.0, 6.0, 8.0 ] );
let Z = new Float64Array( [ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 ] );
const WR = new Float64Array( N );
const WI = new Float64Array( N );

// Using the standard interface (ilo, ihi, iloz and ihiz are 0-based):
let info = dlahqr( 'column-major', true, true, N, 0, N - 1, H, N, WR, 1, WI, 1, 0, N - 1, Z, N );
console.log( 'info = %d', info );
console.log( WR, WI );

// Using the strided interface:
H = new Float64Array( [ 1.0, 4.0, 0.0, 2.0, 5.0, 7.0, 3.0, 6.0, 8.0 ] );
Z = new Float64Array( [ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 ] );
info = dlahqr.strided( true, true, N, 0, N - 1, H, 1, N, 0, WR, 1, 0, WI, 1, 0, 0, N - 1, Z, 1, N, 0 );
console.log( 'info = %d', info );
console.log( WR, WI );

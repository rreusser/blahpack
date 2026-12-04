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
import zlaHerfsxExtended from './../lib/index.js';

// Construct a 2x2 Hermitian matrix A (column-major).
const A = new Complex128Array( 4 );
const Av = new Float64Array( A.buffer );
const AF = new Complex128Array( 4 );
const AFv = new Float64Array( AF.buffer );
const IPIV = new Int32Array( [ 0, 1 ] );
const c = new Float64Array( [ 1.0, 1.0 ] );
const B = new Complex128Array( 2 );
const Bv = new Float64Array( B.buffer );
const Y = new Complex128Array( 2 );
const berrOut = new Float64Array( 1 );
const errBndsNorm = new Float64Array( 3 );
const errBndsComp = new Float64Array( 3 );
const RES = new Complex128Array( 2 );
const AYB = new Float64Array( 2 );
const DY = new Complex128Array( 2 );
const yTail = new Complex128Array( 2 );

Av[ 0 ] = 4.0;
Av[ 2 ] = 1.0;
Av[ 3 ] = 1.0;
Av[ 4 ] = 1.0;
Av[ 5 ] = -1.0;
Av[ 6 ] = 3.0;
AFv.set( Av );
Bv[ 0 ] = 1.0;
Bv[ 2 ] = 2.0;

zlaHerfsxExtended.strided( 1, 'upper', 2, 1, A, 1, 2, 0, AF, 1, 2, 0, IPIV, 1, 0, false, c, 1, 0, B, 1, 2, 0, Y, 1, 2, 0, berrOut, 1, 0, 2, errBndsNorm, 1, 1, 0, errBndsComp, 1, 1, 0, RES, 1, 0, AYB, 1, 0, DY, 1, 0, yTail, 1, 0, 1e-10, 10, 0.5, 0.25, false );
console.log( berrOut ); // eslint-disable-line no-console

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
import zhptrf from '../../zhptrf/lib/base.js';
import zhptri from './../lib/base.js';

// 2x2 Hermitian positive definite matrix (upper packed): A = [ 4, 1+2i; 1-2i, 5 ]
const AP = new Complex128Array( [ 4.0, 0.0, 1.0, 2.0, 5.0, 0.0 ] );
const IPIV = new Int32Array( 2 );
const WORK = new Complex128Array( 2 );

// Factor
zhptrf( 'upper', 2, AP, 1, 0, IPIV, 1, 0 );

// Invert
const info = zhptri( 'upper', 2, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
console.log( 'info:', info ); // eslint-disable-line no-console

const view = reinterpret( AP, 0 );
console.log( 'inv(A) packed:', view ); // eslint-disable-line no-console

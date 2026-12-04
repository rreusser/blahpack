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
import zsptrf from '../../zsptrf/lib/base.js';
import zsptri from './../lib/base.js';

// 2x2 complex symmetric matrix (upper packed): A = [ 2+i, 1+2i; 1+2i, 3+i ]
const AP = new Complex128Array( [ 2.0, 1.0, 1.0, 2.0, 3.0, 1.0 ] );
const IPIV = new Int32Array( 2 );
const WORK = new Complex128Array( 2 );

// Factor
zsptrf( 'upper', 2, AP, 1, 0, IPIV, 1, 0 );

// Invert
const info = zsptri( 'upper', 2, AP, 1, 0, IPIV, 1, 0, WORK, 1, 0 );
console.log( 'info:', info ); // eslint-disable-line no-console

const view = reinterpret( AP, 0 );
console.log( 'inv(A) packed:', view ); // eslint-disable-line no-console

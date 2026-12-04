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
import ztbtrs from './../lib/index.js';

// Upper triangular band matrix with KD=1, N=3, Dense: [3  1+i  0; 0  4  2; 0  0  5]

const AB = new Complex128Array( [ 0, 0, 3, 0, 1, 1, 4, 0, 2, 0, 5, 0 ] );
const B = new Complex128Array( [ 1, 0, 2, 0, 3, 0 ] );

const info = ztbtrs( 'column-major', 'upper', 'no-transpose', 'non-unit', 3, 1, 1, AB, 2, B, 3 );
console.log( 'info:', info ); // eslint-disable-line no-console
console.log( 'x (re/im pairs):', reinterpret( B, 0 ) ); // eslint-disable-line no-console

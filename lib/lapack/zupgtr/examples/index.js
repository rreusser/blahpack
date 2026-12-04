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
import zhptrd from './../../zhptrd/lib/index.js';
import { reinterpret } from '../../../util.js';
import zupgtr from './../lib/index.js';

// 3x3 Hermitian upper packed:
const N = 3;
const AP = new Complex128Array([
	3,
	0,
	1,
	-1,
	2,
	0,
	0,
	0,
	1,
	-1,
	1,
	0
]);
const d = new Float64Array( N );
const e = new Float64Array( N - 1 );
const TAU = new Complex128Array( N - 1 );

zhptrd( 'column-major', 'upper', N, AP, d, 1, e, 1, TAU, 1 );

const Q = new Complex128Array( N * N );
const WORK = new Complex128Array( N );

zupgtr( 'column-major', 'upper', N, AP, TAU, 1, Q, N, WORK );

console.log( 'Unitary matrix Q:', reinterpret( Q, 0 ) ); // eslint-disable-line no-console

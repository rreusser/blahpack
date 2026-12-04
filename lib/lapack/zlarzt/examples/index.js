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
import zlarzt from './../lib/index.js';

const K = 2;
const N = 5;

const V = new Complex128Array([
	0.3,
	0.1,
	-0.5,
	0.2,
	0.7,
	-0.4,
	0.0,
	0.0,
	0.0,
	0.0,
	0.1,
	0.6,
	0.4,
	-0.3,
	-0.2,
	0.5,
	0.0,
	0.0,
	0.0,
	0.0
]);
const TAU = new Complex128Array( [ 0.8, -0.3, 0.5, 0.2 ] );
const T = new Complex128Array( K * K );

zlarzt.strided( 'backward', 'rowwise', N, K, V, 1, K, 0, TAU, 1, 0, T, 1, K, 0 );

console.log( reinterpret( T, 0 ) ); // eslint-disable-line no-console

/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlatrz from './../lib/index.js';

const WORK2 = new Float64Array( 3 );
const WORK = new Float64Array( 3 );
const TAU2 = new Float64Array( 3 );
const TAU = new Float64Array( 3 );
const A2 = new Float64Array([
	4.0,
	0.0,
	0.0,
	1.0,
	5.0,
	0.0,
	2.0,
	1.0,
	6.0,
	3.0,
	2.0,
	1.0,
	1.0,
	4.0,
	2.0
]);
const A = new Float64Array([
	4.0,
	0.0,
	0.0,
	1.0,
	5.0,
	0.0,
	2.0,
	1.0,
	6.0,
	3.0,
	2.0,
	1.0,
	1.0,
	4.0,
	2.0
]);

// Using the standard interface:
dlatrz( 'column-major', 3, 5, 2, A, 3, TAU, 1, WORK );
console.log( TAU ); // eslint-disable-line no-console

// Using the strided interface:
dlatrz.strided( 3, 5, 2, A2, 1, 3, 0, TAU2, 1, 0, WORK2, 1, 0 );
console.log( TAU2 ); // eslint-disable-line no-console

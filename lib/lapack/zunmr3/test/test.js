/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax */


// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zunmr3 from './../lib/index.js';


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof zunmr3, 'function', 'main export is a function' );
});

test( 'main export has an strided method', function t() {
	assert.strictEqual( typeof zunmr3.strided, 'function', 'has strided method' );
});

test( 'main: quick return when M=0', function t() {

	const A = new Complex128Array( 4 );
	const TAU = new Complex128Array( 2 );
	const C = new Complex128Array( 1 );
	const WORK = new Complex128Array( 1 );
	const info = zunmr3( 'column-major', 'left', 'no-transpose', 0, 2, 0, 0, A, 2, TAU, 1, C, 1, WORK ); // eslint-disable-line max-len
	assert.strictEqual( info, 0, 'returns INFO=0' );
});

test( 'main: quick return when N=0', function t() {

	const A = new Complex128Array( 4 );
	const TAU = new Complex128Array( 2 );
	const C = new Complex128Array( 1 );
	const WORK = new Complex128Array( 1 );
	const info = zunmr3( 'column-major', 'left', 'no-transpose', 2, 0, 0, 0, A, 2, TAU, 1, C, 2, WORK ); // eslint-disable-line max-len
	assert.strictEqual( info, 0, 'returns INFO=0' );
});

test( 'main: quick return when K=0', function t() {

	const A = new Complex128Array( 4 );
	const TAU = new Complex128Array( 2 );
	const C = new Complex128Array( 4 );
	const WORK = new Complex128Array( 2 );
	const info = zunmr3( 'column-major', 'left', 'no-transpose', 2, 2, 0, 0, A, 2, TAU, 1, C, 2, WORK ); // eslint-disable-line max-len
	assert.strictEqual( info, 0, 'returns INFO=0' );
});

test( 'main: strided method is the strided wrapper', function t() {

	const A = new Complex128Array( 4 );
	const TAU = new Complex128Array( 2 );
	const C = new Complex128Array( 4 );
	const WORK = new Complex128Array( 2 );
	const info = zunmr3.strided( 'left', 'no-transpose', 2, 2, 0, 0, A, 1, 2, 0, TAU, 1, 0, C, 1, 2, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( info, 0, 'returns INFO=0' );
});

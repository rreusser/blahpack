/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax */


// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dormr3 from './../lib/index.js';


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof dormr3, 'function', 'main export is a function' );
});

test( 'main export has an strided method', function t() {
	assert.strictEqual( typeof dormr3.strided, 'function', 'has strided method' );
});

test( 'main: quick return when M=0', function t() {

	const A = new Float64Array( 4 );
	const TAU = new Float64Array( 2 );
	const C = new Float64Array( 1 );
	const WORK = new Float64Array( 1 );
	const info = dormr3( 'column-major', 'left', 'no-transpose', 0, 2, 0, 0, A, 2, TAU, 1, C, 1, WORK ); // eslint-disable-line max-len
	assert.strictEqual( info, 0, 'returns INFO=0' );
});

test( 'main: quick return when N=0', function t() {

	const A = new Float64Array( 4 );
	const TAU = new Float64Array( 2 );
	const C = new Float64Array( 1 );
	const WORK = new Float64Array( 1 );
	const info = dormr3( 'column-major', 'left', 'no-transpose', 2, 0, 0, 0, A, 2, TAU, 1, C, 2, WORK ); // eslint-disable-line max-len
	assert.strictEqual( info, 0, 'returns INFO=0' );
});

test( 'main: quick return when K=0 leaves C unchanged', function t() {

	const A = new Float64Array( 4 );
	const TAU = new Float64Array( 2 );
	const C = new Float64Array([ 1, 2, 3, 4 ]);
	const Cexpected = new Float64Array([ 1, 2, 3, 4 ]);
	const WORK = new Float64Array( 2 );
	const info = dormr3( 'column-major', 'left', 'no-transpose', 2, 2, 0, 0, A, 2, TAU, 1, C, 2, WORK ); // eslint-disable-line max-len
	assert.strictEqual( info, 0, 'returns INFO=0' );
	assert.deepStrictEqual( C, Cexpected, 'C unchanged' );
});

test( 'main: strided method is the strided wrapper', function t() {

	const A = new Float64Array( 4 );
	const TAU = new Float64Array( 2 );
	const C = new Float64Array( 4 );
	const WORK = new Float64Array( 2 );
	const info = dormr3.strided( 'left', 'no-transpose', 2, 2, 0, 0, A, 1, 2, 0, TAU, 1, 0, C, 1, 2, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( info, 0, 'returns INFO=0' );
});

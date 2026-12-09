/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dsytf2 from './../lib/strided.js';

// FIXTURES //

import _4x4_lower from './fixtures/4x4_lower.json' with { type: 'json' };
import _4x4_upper from './fixtures/4x4_upper.json' with { type: 'json' };
import _4x4_indef_lower from './fixtures/4x4_indef_lower.json' with { type: 'json' };
import _4x4_indef_upper from './fixtures/4x4_indef_upper.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import singular from './fixtures/singular.json' with { type: 'json' };
import _5x5_lower from './fixtures/5x5_lower.json' with { type: 'json' };
import _5x5_upper from './fixtures/5x5_upper.json' with { type: 'json' };
import _4x4_offcol_rowmax_upper from './fixtures/4x4_offcol_rowmax_upper.json' with { type: 'json' };
import _4x4_offcol_rowmax_lower from './fixtures/4x4_offcol_rowmax_lower.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two numbers are approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Converts Fortran 1-based IPIV to 0-based JS IPIV.
* Positive values: subtract 1. Negative values: unchanged (already encodes 0-based via ~kp).
*/
function convertIPIV( fipiv ) {
	const out = [];
	let i;
	for ( i = 0; i < fipiv.length; i++ ) {
		if ( fipiv[ i ] > 0 ) {
			out.push( fipiv[ i ] - 1 );
		} else {
			out.push( fipiv[ i ] );
		}
	}
	return out;
}

/**
* Converts a typed array to a plain array.
*
* @private
* @param {TypedArray} arr - input array
* @returns {Array} output array
*/
function toArray( arr ) {
	const out = [];
	let i;
	for ( i = 0; i < arr.length; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}

// TESTS //

test( 'dsytf2: 4x4_lower', function t() {

	const ipiv = new Int32Array( 4 );
	const tc = _4x4_lower;
	const A = new Float64Array([
		2,
		-1,
		0,
		0,
		0,
		2,
		-1,
		0,
		0,
		0,
		2,
		-1,
		0,
		0,
		0,
		2
	]);
	const info = dsytf2( 'lower', 4, A, 1, 4, 0, ipiv, 1, 0 );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsytf2: 4x4_upper', function t() {

	const ipiv = new Int32Array( 4 );
	const tc = _4x4_upper;
	const A = new Float64Array([
		2,
		0,
		0,
		0,
		-1,
		2,
		0,
		0,
		0,
		-1,
		2,
		0,
		0,
		0,
		-1,
		2
	]);
	const info = dsytf2( 'upper', 4, A, 1, 4, 0, ipiv, 1, 0 );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsytf2: 4x4_indef_lower', function t() {

	const ipiv = new Int32Array( 4 );
	const tc = _4x4_indef_lower;
	const A = new Float64Array([
		0,
		1,
		2,
		3,
		0,
		0,
		4,
		5,
		0,
		0,
		0,
		6,
		0,
		0,
		0,
		0
	]);
	const info = dsytf2( 'lower', 4, A, 1, 4, 0, ipiv, 1, 0 );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsytf2: 4x4_indef_upper', function t() {

	const ipiv = new Int32Array( 4 );
	const tc = _4x4_indef_upper;
	const A = new Float64Array([
		0,
		0,
		0,
		0,
		1,
		0,
		0,
		0,
		2,
		4,
		0,
		0,
		3,
		5,
		6,
		0
	]);
	const info = dsytf2( 'upper', 4, A, 1, 4, 0, ipiv, 1, 0 );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsytf2: n_zero', function t() {

	const ipiv = new Int32Array( 1 );
	const A = new Float64Array( 1 );
	const info = dsytf2( 'lower', 0, A, 1, 1, 0, ipiv, 1, 0 );
	assert.equal( info, 0, 'info' );
});

test( 'dsytf2: n_one', function t() {

	const ipiv = new Int32Array( 1 );
	const tc = n_one;
	const A = new Float64Array([ 5.0 ]);
	const info = dsytf2( 'lower', 1, A, 1, 1, 0, ipiv, 1, 0 );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsytf2: singular', function t() {

	const ipiv = new Int32Array( 2 );
	const tc = singular;
	const A = new Float64Array([ 0, 0, 0, 0 ]);
	const info = dsytf2( 'lower', 2, A, 1, 2, 0, ipiv, 1, 0 );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsytf2: 5x5_lower', function t() {

	const ipiv = new Int32Array( 5 );
	const tc = _5x5_lower;
	const A = new Float64Array([
		1,
		-2,
		0,
		3,
		1,
		0,
		0,
		4,
		-1,
		2,
		0,
		0,
		-3,
		2,
		0,
		0,
		0,
		0,
		1,
		-2,
		0,
		0,
		0,
		0,
		4
	]);
	const info = dsytf2( 'lower', 5, A, 1, 5, 0, ipiv, 1, 0 );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsytf2: 5x5_upper', function t() {

	const ipiv = new Int32Array( 5 );
	const tc = _5x5_upper;
	const A = new Float64Array( 25 );
	A[ 0 ] = 1;
	A[ 5 ] = -2;
	A[ 6 ] = 0;
	A[ 10 ] = 0;
	A[ 11 ] = 4;
	A[ 12 ] = -3;
	A[ 15 ] = 3;
	A[ 16 ] = -1;
	A[ 17 ] = 2;
	A[ 18 ] = 1;
	A[ 20 ] = 1;
	A[ 21 ] = 2;
	A[ 22 ] = 0;
	A[ 23 ] = -2;
	A[ 24 ] = 4;
	const info = dsytf2( 'upper', 5, A, 1, 5, 0, ipiv, 1, 0 );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsytf2: 4x4_offcol_rowmax_upper (the off-column part of ROWMAX selects a 2x2 pivot)', function t() {
	const tc = _4x4_offcol_rowmax_upper;
	const ipiv = new Int32Array( 4 );
	const A = new Float64Array([ 2, 0, 0, 0, 0.5, 3, 0, 0, 0.2, 10, 1, 0, 0.3, 0.4, 1, 0.01 ]);
	const info = dsytf2( 'upper', 4, A, 1, 4, 0, ipiv, 1, 0 );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dsytf2: 4x4_offcol_rowmax_lower (the off-column part of ROWMAX selects a 2x2 pivot)', function t() {
	const tc = _4x4_offcol_rowmax_lower;
	const ipiv = new Int32Array( 4 );
	const A = new Float64Array([ 0.01, 1, 0.4, 0.3, 0, 1, 10, 0.2, 0, 0, 3, 0.5, 0, 0, 0, 2 ]);
	const info = dsytf2( 'lower', 4, A, 1, 4, 0, ipiv, 1, 0 );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

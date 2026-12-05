/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dsygv from './../lib/strided.js';

// FIXTURES //

import itype1_v_upper from './fixtures/itype1_v_upper.json' with { type: 'json' };
import itype1_v_lower from './fixtures/itype1_v_lower.json' with { type: 'json' };
import itype1_n_lower from './fixtures/itype1_n_lower.json' with { type: 'json' };
import itype2_v_upper from './fixtures/itype2_v_upper.json' with { type: 'json' };
import itype3_v_lower from './fixtures/itype3_v_lower.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import not_posdef from './fixtures/not_posdef.json' with { type: 'json' };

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
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	// Normwise: entries at rounding level (mathematically zero) differ from
	// the reference by rounding, which only the array's scale can judge
	// (tickets 0133, 0145).
	scale = 0.0;
	for ( i = 0; i < expected.length; i++ ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) / scale <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}

// A = [4 2 1; 2 5 3; 1 3 6], B = [4 2 0; 2 5 1; 0 1 3]

/**
* MakeAUpper.
*
* @private
* @returns {*} result
*/
function makeAUpper( ) {
	return new Float64Array([
		4.0,
		0.0,
		0.0,
		2.0,
		5.0,
		0.0,
		1.0,
		3.0,
		6.0
	]);
}

/**
* MakeALower.
*
* @private
* @returns {*} result
*/
function makeALower( ) {
	return new Float64Array([
		4.0,
		2.0,
		1.0,
		0.0,
		5.0,
		3.0,
		0.0,
		0.0,
		6.0
	]);
}

/**
* MakeBUpper.
*
* @private
* @returns {*} result
*/
function makeBUpper( ) {
	return new Float64Array([
		4.0,
		0.0,
		0.0,
		2.0,
		5.0,
		0.0,
		0.0,
		1.0,
		3.0
	]);
}

/**
* MakeBLower.
*
* @private
* @returns {*} result
*/
function makeBLower( ) {
	return new Float64Array([
		4.0,
		2.0,
		0.0,
		0.0,
		5.0,
		1.0,
		0.0,
		0.0,
		3.0
	]);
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

test( 'dsygv: itype1_v_upper', function t() {

	const tc = itype1_v_upper;
	const A = makeAUpper();
	const B = makeBUpper();
	const w = new Float64Array( 3 );
	const WORK = new Float64Array( 100 );
	const info = dsygv( 1, 'compute-vectors', 'upper', 3, A, 1, 3, 0, B, 1, 3, 0, w, 1, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assertArrayClose( toArray( w ), tc.w, 1e-14, 'w' );
	const absA = toArray( A ).map( Math.abs );
	const absExpected = tc.A.map( Math.abs );
	assertArrayClose( absA, absExpected, 1e-12, 'A' );
});

test( 'dsygv: itype1_v_lower', function t() {

	const tc = itype1_v_lower;
	const A = makeALower();
	const B = makeBLower();
	const w = new Float64Array( 3 );
	const WORK = new Float64Array( 100 );
	const info = dsygv( 1, 'compute-vectors', 'lower', 3, A, 1, 3, 0, B, 1, 3, 0, w, 1, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assertArrayClose( toArray( w ), tc.w, 1e-14, 'w' );
	const absA = toArray( A ).map( Math.abs );
	const absExpected = tc.A.map( Math.abs );
	assertArrayClose( absA, absExpected, 1e-12, 'A' );
});

test( 'dsygv: itype1_n_lower (eigenvalues only)', function t() {

	const tc = itype1_n_lower;
	const A = makeALower();
	const B = makeBLower();
	const w = new Float64Array( 3 );
	const WORK = new Float64Array( 100 );
	const info = dsygv( 1, 'no-vectors', 'lower', 3, A, 1, 3, 0, B, 1, 3, 0, w, 1, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assertArrayClose( toArray( w ), tc.w, 1e-14, 'w' );
});

test( 'dsygv: itype2_v_upper', function t() {

	const tc = itype2_v_upper;
	const A = makeAUpper();
	const B = makeBUpper();
	const w = new Float64Array( 3 );
	const WORK = new Float64Array( 100 );
	const info = dsygv( 2, 'compute-vectors', 'upper', 3, A, 1, 3, 0, B, 1, 3, 0, w, 1, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assertArrayClose( toArray( w ), tc.w, 1e-13, 'w' );
});

test( 'dsygv: itype3_v_lower', function t() {

	const tc = itype3_v_lower;
	const A = makeALower();
	const B = makeBLower();
	const w = new Float64Array( 3 );
	const WORK = new Float64Array( 100 );
	const info = dsygv( 3, 'compute-vectors', 'lower', 3, A, 1, 3, 0, B, 1, 3, 0, w, 1, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assertArrayClose( toArray( w ), tc.w, 1e-13, 'w' );
});

test( 'dsygv: n_zero', function t() {

	const tc = n_zero;
	const A = new Float64Array( 1 );
	const B = new Float64Array( 1 );
	const w = new Float64Array( 1 );
	const WORK = new Float64Array( 1 );
	const info = dsygv( 1, 'compute-vectors', 'upper', 0, A, 1, 1, 0, B, 1, 1, 0, w, 1, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
});

test( 'dsygv: n_one', function t() {

	const tc = n_one;
	const A = new Float64Array([ 6.0 ]);
	const B = new Float64Array([ 2.0 ]);
	const w = new Float64Array( 1 );
	const WORK = new Float64Array( 100 );
	const info = dsygv( 1, 'compute-vectors', 'upper', 1, A, 1, 1, 0, B, 1, 1, 0, w, 1, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assertClose( w[ 0 ], tc.w1, 1e-14, 'w1' );
	assertClose( A[ 0 ], tc.A1, 1e-14, 'A1' );
});

test( 'dsygv: not_posdef', function t() {

	const tc = not_posdef;
	const A = new Float64Array([ 1.0, 0.0, 0.0, 1.0 ]);
	const B = new Float64Array([ -1.0, 0.0, 0.0, 1.0 ]);
	const w = new Float64Array( 2 );
	const WORK = new Float64Array( 100 );
	const info = dsygv( 1, 'compute-vectors', 'lower', 2, A, 1, 2, 0, B, 1, 2, 0, w, 1, 0, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
});

/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlasyf from './../lib/strided.js';

// FIXTURES //

import _6x6_lower_nb3 from './fixtures/6x6_lower_nb3.json' with { type: 'json' };
import _6x6_upper_nb3 from './fixtures/6x6_upper_nb3.json' with { type: 'json' };
import _6x6_indef_lower_nb3 from './fixtures/6x6_indef_lower_nb3.json' with { type: 'json' };
import _6x6_indef_upper_nb3 from './fixtures/6x6_indef_upper_nb3.json' with { type: 'json' };
import _4x4_upper_nb2_nan_rowmax from './fixtures/4x4_upper_nb2_nan_rowmax.json' with { type: 'json' };
import _4x4_lower_nb2_nan_rowmax from './fixtures/4x4_lower_nb2_nan_rowmax.json' with { type: 'json' };
import _4x4_upper_nb2_rowmax_raised from './fixtures/4x4_upper_nb2_rowmax_raised.json' with { type: 'json' };
import _4x4_lower_nb2_rowmax_raised from './fixtures/4x4_lower_nb2_rowmax_raised.json' with { type: 'json' };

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
* ConvertIPIV.
*
* @private
* @param {*} fipiv - fipiv
* @returns {*} result
*/
function convertIPIV( fipiv ) {
	const out = [];
	let i;
	for ( i = 0; i < fipiv.length; i++ ) {
		if ( fipiv[ i ] > 0 ) {
			out.push( fipiv[ i ] - 1 );
		} else if ( fipiv[ i ] < 0 ) {
			out.push( fipiv[ i ] );
		} else {
			out.push( 0 );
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

test( 'dlasyf: 6x6_lower_nb3', function t() {
	const kb = new Int32Array( 1 );

	const tc = _6x6_lower_nb3;
	const A = new Float64Array( 36 );
	A[ 0 ] = 2;
	A[ 1 ] = -1;
	A[ 2 ] = 0;
	A[ 3 ] = 1;
	A[ 4 ] = 0;
	A[ 5 ] = 0;
	A[ 7 ] = 3;
	A[ 8 ] = -1;
	A[ 9 ] = 0;
	A[ 10 ] = 1;
	A[ 11 ] = 0;
	A[ 14 ] = 2;
	A[ 15 ] = -1;
	A[ 16 ] = 0;
	A[ 17 ] = 1;
	A[ 21 ] = 4;
	A[ 22 ] = -1;
	A[ 23 ] = 0;
	A[ 28 ] = 3;
	A[ 29 ] = -1;
	A[ 35 ] = 2;
	const ipiv = new Int32Array( 6 );
	const W = new Float64Array( 36 );
	const result = dlasyf( 'lower', 6, 3, kb, A, 1, 6, 0, ipiv, 1, 0, W, 1, 6, 0 );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dlasyf: 6x6_upper_nb3', function t() {
	const kb = new Int32Array( 1 );

	const tc = _6x6_upper_nb3;
	const A = new Float64Array( 36 );
	A[ 0 ] = 2;
	A[ 6 ] = -1;
	A[ 7 ] = 3;
	A[ 13 ] = -1;
	A[ 14 ] = 2;
	A[ 18 ] = 1;
	A[ 21 ] = 4;
	A[ 25 ] = 1;
	A[ 27 ] = -1;
	A[ 28 ] = 3;
	A[ 32 ] = 1;
	A[ 34 ] = -1;
	A[ 35 ] = 2;
	const ipiv = new Int32Array( 6 );
	const W = new Float64Array( 36 );
	const result = dlasyf( 'upper', 6, 3, kb, A, 1, 6, 0, ipiv, 1, 0, W, 1, 6, 0 );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dlasyf: 6x6_indef_lower_nb3', function t() {
	const kb = new Int32Array( 1 );

	const tc = _6x6_indef_lower_nb3;
	const A = new Float64Array( 36 );
	A[ 0 ] = 0;
	A[ 1 ] = 3;
	A[ 2 ] = 1;
	A[ 3 ] = 2;
	A[ 4 ] = 0;
	A[ 5 ] = 1;
	A[ 7 ] = 0;
	A[ 8 ] = 2;
	A[ 9 ] = 1;
	A[ 10 ] = 3;
	A[ 11 ] = 0;
	A[ 14 ] = 0;
	A[ 15 ] = 1;
	A[ 16 ] = 2;
	A[ 17 ] = 3;
	A[ 21 ] = 5;
	A[ 22 ] = 1;
	A[ 23 ] = 2;
	A[ 28 ] = 0;
	A[ 29 ] = 1;
	A[ 35 ] = 0;
	const ipiv = new Int32Array( 6 );
	const W = new Float64Array( 36 );
	const result = dlasyf( 'lower', 6, 3, kb, A, 1, 6, 0, ipiv, 1, 0, W, 1, 6, 0 );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dlasyf: 6x6_indef_upper_nb3', function t() {
	const kb = new Int32Array( 1 );

	const tc = _6x6_indef_upper_nb3;
	const A = new Float64Array( 36 );
	A[ 0 ] = 0;
	A[ 6 ] = 3;
	A[ 7 ] = 0;
	A[ 12 ] = 1;
	A[ 13 ] = 2;
	A[ 14 ] = 0;
	A[ 18 ] = 2;
	A[ 19 ] = 1;
	A[ 20 ] = 1;
	A[ 21 ] = 5;
	A[ 24 ] = 0;
	A[ 25 ] = 3;
	A[ 26 ] = 2;
	A[ 27 ] = 1;
	A[ 28 ] = 0;
	A[ 30 ] = 1;
	A[ 31 ] = 0;
	A[ 32 ] = 3;
	A[ 33 ] = 2;
	A[ 34 ] = 1;
	A[ 35 ] = 0;
	const ipiv = new Int32Array( 6 );
	const W = new Float64Array( 36 );
	const result = dlasyf( 'upper', 6, 3, kb, A, 1, 6, 0, ipiv, 1, 0, W, 1, 6, 0 );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

/**
* Asserts that an array matches a fixture whose NaN entries were printed as 0 and flagged in a mask: NaN exactly where flagged, every other entry within a relative tolerance.
*
* @private
* @param {Float64Array} actual - actual values
* @param {Array} values - fixture values (NaN printed as 0)
* @param {Array} mask - fixture mask (1 where the reference value is NaN)
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertMasked( actual, values, mask, tol, msg ) {
	let i;
	assert.equal( actual.length, values.length, msg + ': length mismatch' );
	for ( i = 0; i < values.length; i++ ) {
		if ( mask[ i ] === 1 ) {
			assert.ok( Number.isNaN( actual[ i ] ), msg + '[' + i + '] is NaN, got ' + actual[ i ] );
		} else {
			assertClose( actual[ i ], values[ i ], tol, msg + '[' + i + ']' );
		}
	}
}

test( 'dlasyf: 4x4_upper_nb2_nan_rowmax (ticket 0058: ROWMAX = MAX( ROWMAX, NaN ) keeps ROWMAX, so the 1x1 pivot IMAX is chosen)', function t() {
	const tc = _4x4_upper_nb2_nan_rowmax;
	const kb = new Int32Array( 1 );
	const A = new Float64Array( [ 1.0, 0.0, 0.0, 0.0, NaN, 4.0, 0.0, 0.0, 0.5, 1.0, 2.0, 0.0, 1.0, 5.0, 2.0, 0.1 ] );
	const ipiv = new Int32Array( 4 );
	const W = new Float64Array( 8 );
	const result = dlasyf( 'upper', 4, 2, kb, A, 1, 4, 0, ipiv, 1, 0, W, 1, 4, 0 );
	assertMasked( A, tc.a, tc.a_nan, 1e-14, 'a' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dlasyf: 4x4_lower_nb2_nan_rowmax (ticket 0058: ROWMAX = MAX( ROWMAX, NaN ) keeps ROWMAX, so the 1x1 pivot IMAX is chosen)', function t() {
	const tc = _4x4_lower_nb2_nan_rowmax;
	const kb = new Int32Array( 1 );
	const A = new Float64Array( [ 0.1, 2.0, 5.0, 1.0, 0.0, 2.0, 1.0, 0.5, 0.0, 0.0, 4.0, NaN, 0.0, 0.0, 0.0, 1.0 ] );
	const ipiv = new Int32Array( 4 );
	const W = new Float64Array( 8 );
	const result = dlasyf( 'lower', 4, 2, kb, A, 1, 4, 0, ipiv, 1, 0, W, 1, 4, 0 );
	assertMasked( A, tc.a, tc.a_nan, 1e-14, 'a' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dlasyf: 4x4_upper_nb2_rowmax_raised (the last step of the row search raises ROWMAX, so a 2x2 pivot is chosen)', function t() {
	const tc = _4x4_upper_nb2_rowmax_raised;
	const kb = new Int32Array( 1 );
	const A = new Float64Array( [ 1.0, 0.0, 0.0, 0.0, 8.0, 4.0, 0.0, 0.0, 0.5, 1.0, 2.0, 0.0, 1.0, 5.0, 2.0, 0.1 ] );
	const ipiv = new Int32Array( 4 );
	const W = new Float64Array( 8 );
	const result = dlasyf( 'upper', 4, 2, kb, A, 1, 4, 0, ipiv, 1, 0, W, 1, 4, 0 );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'dlasyf: 4x4_lower_nb2_rowmax_raised (the last step of the row search raises ROWMAX, so a 2x2 pivot is chosen)', function t() {
	const tc = _4x4_lower_nb2_rowmax_raised;
	const kb = new Int32Array( 1 );
	const A = new Float64Array( [ 0.1, 2.0, 5.0, 1.0, 0.0, 2.0, 1.0, 0.5, 0.0, 0.0, 4.0, 8.0, 0.0, 0.0, 0.0, 1.0 ] );
	const ipiv = new Int32Array( 4 );
	const W = new Float64Array( 8 );
	const result = dlasyf( 'lower', 4, 2, kb, A, 1, 4, 0, ipiv, 1, 0, W, 1, 4, 0 );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
	assert.equal( result, tc.info, 'info' );
	assert.equal( kb[ 0 ], tc.kb, 'kb' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dsygs2 from './../lib/strided.js';
import dpotrf from '../../dpotrf/lib/base.js';

// FIXTURES //

import itype1_upper from './fixtures/itype1_upper.json' with { type: 'json' };
import itype1_lower from './fixtures/itype1_lower.json' with { type: 'json' };
import itype2_upper from './fixtures/itype2_upper.json' with { type: 'json' };
import itype2_lower from './fixtures/itype2_lower.json' with { type: 'json' };
import itype3_upper from './fixtures/itype3_upper.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import roundoff_itype2_upper from './fixtures/roundoff_itype2_upper.json' with { type: 'json' };
import roundoff_itype2_lower from './fixtures/roundoff_itype2_lower.json' with { type: 'json' };
import roundoff_itype3_upper from './fixtures/roundoff_itype3_upper.json' with { type: 'json' };
import roundoff_itype3_lower from './fixtures/roundoff_itype3_lower.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two arrays are element-wise identical.
*
* @private
* @param {Collection} actual - actual values
* @param {Collection} expected - expected values
* @param {string} msg - assertion message
*/
function assertArrayEqual( actual, expected, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assert.strictEqual( actual[ i ], expected[ i ], msg + '[' + i + ']' );
	}
}

// Build the symmetric positive definite B matrix and factorize it
// B = [4 2 0; 2 5 1; 0 1 3]
/**
* MakeBUpper.
*
* @private
* @returns {*} result
*/
function makeBUpper() {
	const B = new Float64Array([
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
	dpotrf( 'upper', 3, B, 1, 3, 0 );
	return B;
}

/**
* MakeBLower.
*
* @private
* @returns {*} result
*/
function makeBLower() {
	const B = new Float64Array([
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
	dpotrf( 'lower', 3, B, 1, 3, 0 );
	return B;
}

// A = [4 2 1; 2 5 3; 1 3 6]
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

/**
* Returns the non-dyadic 4x4 inputs of the roundoff cases (column-major): the stored triangle of a symmetric A and the triangular factor (U, or L = U^T).
*
* @private
* @param {string} uplo - 'upper' or 'lower'
* @returns {Array<Float64Array>} A and B
*/
function makeRoundoff4( uplo ) {
	const AF = [ [ 1.37, 0.29, -0.61, 0.83 ], [ 0.29, 2.11, 0.47, -0.19 ], [ -0.61, 0.47, 1.73, 0.31 ], [ 0.83, -0.19, 0.31, 2.57 ] ]; // eslint-disable-line max-len
	const U = [ [ 1.9, 0.37, -0.23, 0.71 ], [ 0.0, 2.3, 0.53, -0.41 ], [ 0.0, 0.0, 1.7, 0.67 ], [ 0.0, 0.0, 0.0, 2.9 ] ]; // eslint-disable-line max-len
	const A = new Float64Array( 16 );
	const B = new Float64Array( 16 );
	let i;
	let j;
	for ( j = 0; j < 4; j++ ) {
		for ( i = 0; i < 4; i++ ) {
			if ( ( uplo === 'upper' ) ? ( i <= j ) : ( i >= j ) ) {
				A[ i + ( 4 * j ) ] = AF[ i ][ j ];
			}
			B[ i + ( 4 * j ) ] = ( uplo === 'upper' ) ? U[ i ][ j ] : U[ j ][ i ];
		}
	}
	return [ A, B ];
}


// TESTS //

test( 'dsygs2: itype1_upper', function t() {

	const tc = itype1_upper;
	const A = makeAUpper();
	const B = makeBUpper();
	const info = dsygs2( 1, 'upper', 3, A, 1, 3, 0, B, 1, 3, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( toArray( A ), tc.A, 'A' );
});

test( 'dsygs2: itype1_lower', function t() {

	const tc = itype1_lower;
	const A = makeALower();
	const B = makeBLower();
	const info = dsygs2( 1, 'lower', 3, A, 1, 3, 0, B, 1, 3, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( toArray( A ), tc.A, 'A' );
});

test( 'dsygs2: itype2_upper', function t() {

	const tc = itype2_upper;
	const A = makeAUpper();
	const B = makeBUpper();
	const info = dsygs2( 2, 'upper', 3, A, 1, 3, 0, B, 1, 3, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( toArray( A ), tc.A, 'A' );
});

test( 'dsygs2: itype2_lower', function t() {

	const tc = itype2_lower;
	const A = makeALower();
	const B = makeBLower();
	const info = dsygs2( 2, 'lower', 3, A, 1, 3, 0, B, 1, 3, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( toArray( A ), tc.A, 'A' );
});

test( 'dsygs2: itype3_upper', function t() {

	const tc = itype3_upper;
	const A = makeAUpper();
	const B = makeBUpper();
	const info = dsygs2( 3, 'upper', 3, A, 1, 3, 0, B, 1, 3, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( toArray( A ), tc.A, 'A' );
});

test( 'dsygs2: n_zero', function t() {

	const tc = n_zero;
	const A = new Float64Array( 1 );
	const B = new Float64Array( 1 );
	const info = dsygs2( 1, 'upper', 0, A, 1, 1, 0, B, 1, 1, 0 );
	assert.equal( info, tc.info );
});

test( 'dsygs2: n_one', function t() {

	const tc = n_one;
	const A = new Float64Array([ 9.0 ]);
	const B = new Float64Array([ 3.0 ]);
	const info = dsygs2( 1, 'upper', 1, A, 1, 1, 0, B, 1, 1, 0 );
	assert.equal( info, tc.info );
	assert.strictEqual( A[ 0 ], tc.A11, 'A11' );
});

test( 'dsygs2: roundoff_itype2_upper - diagonal A(k,k) = akk*(bkk*bkk) matches the reference bit for bit', function t() {
	const tc = roundoff_itype2_upper;
	const AB = makeRoundoff4( 'upper' );
	const info = dsygs2( 2, 'upper', 4, AB[ 0 ], 1, 4, 0, AB[ 1 ], 1, 4, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( toArray( AB[ 0 ] ), tc.A, 'A' );
});

test( 'dsygs2: roundoff_itype2_lower - diagonal A(k,k) = akk*(bkk*bkk) matches the reference bit for bit', function t() {
	const tc = roundoff_itype2_lower;
	const AB = makeRoundoff4( 'lower' );
	const info = dsygs2( 2, 'lower', 4, AB[ 0 ], 1, 4, 0, AB[ 1 ], 1, 4, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( toArray( AB[ 0 ] ), tc.A, 'A' );
});

test( 'dsygs2: roundoff_itype3_upper - diagonal A(k,k) = akk*(bkk*bkk) matches the reference bit for bit', function t() {
	const tc = roundoff_itype3_upper;
	const AB = makeRoundoff4( 'upper' );
	const info = dsygs2( 3, 'upper', 4, AB[ 0 ], 1, 4, 0, AB[ 1 ], 1, 4, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( toArray( AB[ 0 ] ), tc.A, 'A' );
});

test( 'dsygs2: roundoff_itype3_lower - diagonal A(k,k) = akk*(bkk*bkk) matches the reference bit for bit', function t() {
	const tc = roundoff_itype3_lower;
	const AB = makeRoundoff4( 'lower' );
	const info = dsygs2( 3, 'lower', 4, AB[ 0 ], 1, 4, 0, AB[ 1 ], 1, 4, 0 );
	assert.equal( info, tc.info );
	assertArrayEqual( toArray( AB[ 0 ] ), tc.A, 'A' );
});

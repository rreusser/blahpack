/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zhptrf from './../lib/strided.js';

// FIXTURES //

import _3x3_upper_hpd from './fixtures/3x3_upper_hpd.json' with { type: 'json' };
import _3x3_lower_hpd from './fixtures/3x3_lower_hpd.json' with { type: 'json' };
import _4x4_indef_upper from './fixtures/4x4_indef_upper.json' with { type: 'json' };
import _4x4_indef_lower from './fixtures/4x4_indef_lower.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import singular from './fixtures/singular.json' with { type: 'json' };
import _4x4_tridiag_lower from './fixtures/4x4_tridiag_lower.json' with { type: 'json' };
import _4x4_tridiag_upper from './fixtures/4x4_tridiag_upper.json' with { type: 'json' };
import n_one_singular from './fixtures/n_one_singular.json' with { type: 'json' };
import _4x4_offcol_rowmax_upper from './fixtures/4x4_offcol_rowmax_upper.json' with { type: 'json' };
import _4x4_offcol_rowmax_lower from './fixtures/4x4_offcol_rowmax_lower.json' with { type: 'json' };
import { assertReference } from '../../../../test/harness/exact.js';
import zhptrf_signed_zeros_upper from './fixtures/zhptrf_signed_zeros_upper.json' with { type: 'json' };
import zhptrf_signed_zeros_lower from './fixtures/zhptrf_signed_zeros_lower.json' with { type: 'json' };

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
*
* @private
* @param {Array} fipiv - Fortran IPIV array
* @returns {Array} JS IPIV array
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

test( 'zhptrf: 3x3_upper_hpd', function t() {

	const tc = _3x3_upper_hpd;
	const ipiv = new Int32Array( 3 );
	const ap = new Complex128Array([
		4, 0, 1, 2, 5, 0, 3, -1, 2, 1, 7, 0
	]);
	const av = reinterpret( ap, 0 );
	const info = zhptrf( 'upper', 3, ap, 1, 0, ipiv, 1, 0 );
	assertArrayClose( toArray( av ), tc.ap, 1e-14, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'zhptrf: 3x3_lower_hpd', function t() {

	const tc = _3x3_lower_hpd;
	const ipiv = new Int32Array( 3 );
	const ap = new Complex128Array([
		4, 0, 1, -2, 3, 1, 5, 0, 2, -1, 7, 0
	]);
	const av = reinterpret( ap, 0 );
	const info = zhptrf( 'lower', 3, ap, 1, 0, ipiv, 1, 0 );
	assertArrayClose( toArray( av ), tc.ap, 1e-14, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'zhptrf: 4x4_indef_upper', function t() {

	const tc = _4x4_indef_upper;
	const ipiv = new Int32Array( 4 );
	const ap = new Complex128Array([
		0, 0, 1, 1, 0, 0, 2, -1, 4, 2, 0, 0, 3, 0.5, 5, -1, 6, 1, 0, 0
	]);
	const av = reinterpret( ap, 0 );
	const info = zhptrf( 'upper', 4, ap, 1, 0, ipiv, 1, 0 );
	assertArrayClose( toArray( av ), tc.ap, 1e-14, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'zhptrf: 4x4_indef_lower', function t() {

	const tc = _4x4_indef_lower;
	const ipiv = new Int32Array( 4 );
	const ap = new Complex128Array([
		0, 0, 1, -1, 2, 1, 3, -0.5, 0, 0, 4, -2, 5, 1, 0, 0, 6, -1, 0, 0
	]);
	const av = reinterpret( ap, 0 );
	const info = zhptrf( 'lower', 4, ap, 1, 0, ipiv, 1, 0 );
	assertArrayClose( toArray( av ), tc.ap, 1e-14, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'zhptrf: n_zero', function t() {

	const ipiv = new Int32Array( 1 );
	const ap = new Complex128Array( 1 );
	const info = zhptrf( 'lower', 0, ap, 1, 0, ipiv, 1, 0 );
	assert.equal( info, 0, 'info' );
});

test( 'zhptrf: n_one', function t() {

	const tc = n_one;
	const ipiv = new Int32Array( 1 );
	const ap = new Complex128Array([ 5, 0 ]);
	const av = reinterpret( ap, 0 );
	const info = zhptrf( 'lower', 1, ap, 1, 0, ipiv, 1, 0 );
	assertArrayClose( toArray( av ), tc.ap, 1e-14, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'zhptrf: singular', function t() {

	const tc = singular;
	const ipiv = new Int32Array( 2 );
	const ap = new Complex128Array([ 0, 0, 0, 0, 0, 0 ]);
	const av = reinterpret( ap, 0 );
	const info = zhptrf( 'lower', 2, ap, 1, 0, ipiv, 1, 0 );
	assertArrayClose( toArray( av ), tc.ap, 1e-14, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'zhptrf: 4x4_tridiag_lower', function t() {

	const tc = _4x4_tridiag_lower;
	const ipiv = new Int32Array( 4 );
	const ap = new Complex128Array([
		2,
		0,
		-1,
		-1,
		0,
		0,
		0,
		0,
		3,
		0,
		-1,
		-2,
		0,
		0,
		4,
		0,
		-1,
		-1,
		3,
		0
	]);
	const av = reinterpret( ap, 0 );
	const info = zhptrf( 'lower', 4, ap, 1, 0, ipiv, 1, 0 );
	assertArrayClose( toArray( av ), tc.ap, 1e-14, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'zhptrf: 4x4_tridiag_upper', function t() {

	const tc = _4x4_tridiag_upper;
	const ipiv = new Int32Array( 4 );
	const ap = new Complex128Array([
		2, 0, -1, 1, 3, 0, 0, 0, -1, 2, 4, 0, 0, 0, 0, 0, -1, 1, 3, 0
	]);
	const av = reinterpret( ap, 0 );
	const info = zhptrf( 'upper', 4, ap, 1, 0, ipiv, 1, 0 );
	assertArrayClose( toArray( av ), tc.ap, 1e-14, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});

test( 'zhptrf: n_one_singular', function t() {

	const tc = n_one_singular;
	const ipiv = new Int32Array( 1 );
	const ap = new Complex128Array([ 0, 0 ]);
	const av = reinterpret( ap, 0 );
	const info = zhptrf( 'upper', 1, ap, 1, 0, ipiv, 1, 0 );
	assertArrayClose( toArray( av ), tc.ap, 1e-14, 'ap' );
	assert.equal( info, tc.info, 'info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), 'ipiv' );
});


// SIGNED ZEROS (ticket 0152) //

// Inputs of the signed-zero cases in test/fortran/test_zhptrf.f90: the upper triangle by columns, as ( re, im ) pairs.
const SZ_UPPER = [ -0.3, 0.0, -3.0, -0.0, 2.0, 0.0, 1.5, 0.0, -0.5, -0.0, -0.05, 0.0, -2.0, 0.0, -1.0, -0.0, 4.0, -0.0, -0.1, 0.0 ];
const SZ_LOWER = [ -0.1, 0.0, 4.0, -0.0, -0.05, 0.0, -1.0, -0.0, -0.5, -0.0, 2.0, 0.0, -2.0, 0.0, 1.5, 0.0, -3.0, -0.0, -0.3, 0.0 ];

/**
* Returns the column-major Hermitian matrix whose upper triangle, by columns, is `upper`; the lower triangle is its conjugate.
*
* @private
* @param {NonNegativeInteger} N - order
* @param {Array} upper - upper triangle as ( re, im ) pairs
* @returns {Float64Array} interleaved matrix
*/
function hermitian( N, upper ) {
	let out;
	let p;
	let i;
	let j;
	out = new Float64Array( 2 * N * N );
	p = 0;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			out[ 2 * ( i + ( j * N ) ) ] = upper[ p ];
			out[ ( 2 * ( i + ( j * N ) ) ) + 1 ] = upper[ p + 1 ];
			if ( i < j ) {
				out[ 2 * ( j + ( i * N ) ) ] = upper[ p ];
				out[ ( 2 * ( j + ( i * N ) ) ) + 1 ] = -upper[ p + 1 ];
			}
			p += 2;
		}
	}
	return out;
}

/**
* Packs the `uplo` triangle of a column-major interleaved matrix, by columns.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order
* @param {Float64Array} M - interleaved matrix
* @returns {Complex128Array} packed matrix
*/
function pack( uplo, N, M ) {
	let out;
	let i;
	let j;
	out = [];
	for ( j = 0; j < N; j++ ) {
		for ( i = ( uplo === 'upper' ) ? 0 : j; i < ( ( uplo === 'upper' ) ? j + 1 : N ); i++ ) {
			out.push( M[ 2 * ( i + ( j * N ) ) ], M[ ( 2 * ( i + ( j * N ) ) ) + 1 ] );
		}
	}
	return new Complex128Array( out );
}

test( 'zhptrf: matches the reference on signed zeros with 2-by-2 pivots (upper), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	let IPIV;
	let info;
	let A;
	A = pack( 'upper', 4, hermitian( 4, SZ_UPPER ) );
	IPIV = new Int32Array( 4 );
	info = zhptrf( 'upper', 4, A, 1, 0, IPIV, 1, 0 );
	assert.equal( info, zhptrf_signed_zeros_upper.info, 'info' );
	assert.deepEqual( Array.from( IPIV ), convertIPIV( zhptrf_signed_zeros_upper.ipiv ), 'ipiv' );
	assertReference( reinterpret( A, 0 ), zhptrf_signed_zeros_upper.ap, 'ap' );
});

test( 'zhptrf: matches the reference on signed zeros with 2-by-2 pivots (lower), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	let IPIV;
	let info;
	let A;
	A = pack( 'lower', 4, hermitian( 4, SZ_LOWER ) );
	IPIV = new Int32Array( 4 );
	info = zhptrf( 'lower', 4, A, 1, 0, IPIV, 1, 0 );
	assert.equal( info, zhptrf_signed_zeros_lower.info, 'info' );
	assert.deepEqual( Array.from( IPIV ), convertIPIV( zhptrf_signed_zeros_lower.ipiv ), 'ipiv' );
	assertReference( reinterpret( A, 0 ), zhptrf_signed_zeros_lower.ap, 'ap' );
});

test( 'zhptrf: 4x4_offcol_rowmax_upper (the off-column part of ROWMAX selects a 2x2 pivot)', function t() {
	const tc = _4x4_offcol_rowmax_upper;
	const AP = new Complex128Array( [ 2, 0, 0.5, 0.1, 3, 0, 0.2, 0.1, 10, 1, 1, 0, 0.3, 0, 0.4, 0.1, 1, 0.5, 0.01, 0 ] );
	const IPIV = new Int32Array( 4 );
	const info = zhptrf( 'upper', 4, AP, 1, 0, IPIV, 1, 0 );
	assertArrayClose( toArray( reinterpret( AP, 0 ) ), tc.ap, 1e-14, 'ap' );
	assert.deepStrictEqual( toArray( IPIV ), convertIPIV( tc.ipiv ), 'ipiv' );
	assert.strictEqual( info, tc.info );
});

test( 'zhptrf: 4x4_offcol_rowmax_lower (the off-column part of ROWMAX selects a 2x2 pivot)', function t() {
	const tc = _4x4_offcol_rowmax_lower;
	const AP = new Complex128Array( [ 0.01, 0, 1, 0.5, 0.4, 0.1, 0.3, 0, 1, 0, 10, 1, 0.2, 0.1, 3, 0, 0.5, 0.1, 2, 0 ] );
	const IPIV = new Int32Array( 4 );
	const info = zhptrf( 'lower', 4, AP, 1, 0, IPIV, 1, 0 );
	assertArrayClose( toArray( reinterpret( AP, 0 ) ), tc.ap, 1e-14, 'ap' );
	assert.deepStrictEqual( toArray( IPIV ), convertIPIV( tc.ipiv ), 'ipiv' );
	assert.strictEqual( info, tc.info );
});

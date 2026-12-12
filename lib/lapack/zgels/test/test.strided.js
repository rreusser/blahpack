/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgels from './../lib/strided.js';

// FIXTURES //

import overdetermined_4x2 from './fixtures/overdetermined_4x2.json' with { type: 'json' };
import underdetermined_2x4 from './fixtures/underdetermined_2x4.json' with { type: 'json' };
import square_3x3 from './fixtures/square_3x3.json' with { type: 'json' };
import conjtrans_mge_n_minnorm from './fixtures/conjtrans_mge_n_minnorm.json' with { type: 'json' };
import conjtrans_mlt_n_ls from './fixtures/conjtrans_mlt_n_ls.json' with { type: 'json' };
import multi_rhs_overdetermined from './fixtures/multi_rhs_overdetermined.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import m_zero from './fixtures/m_zero.json' with { type: 'json' };
import nrhs_zero from './fixtures/nrhs_zero.json' with { type: 'json' };
import overdetermined_6x3 from './fixtures/overdetermined_6x3.json' with { type: 'json' };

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
* Create a Complex128Array from interleaved re/im pairs.
*/
function c128( arr ) {
	const out = new Complex128Array( arr.length / 2 );
	const v = reinterpret( out, 0 );
	let i;
	for ( i = 0; i < arr.length; i++ ) {
		v[ i ] = arr[ i ];
	}
	return out;
}

/**
* Extract n doubles from the Float64 view of a Complex128Array at a given complex offset.
*/
function extractDoubles( C128, complexOffset, nDoubles ) {
	const out = [];
	const v = reinterpret( C128, 0 );
	let i;
	for ( i = 0; i < nDoubles; i++ ) {
		out.push( v[ (complexOffset * 2) + i ] );
	}
	return out;
}

// TESTS //

test( 'zgels: overdetermined_4x2, TRANS=N', function t() {

	const tc = overdetermined_4x2;
	const A = c128( [ 1, 1, 2, 1, 3, 0, 1, 3, 1, 2, 2, 1, 3, 1, 1, 0 ] );
	const B = c128( [ 1, 1, 2, 0, 3, 1, 1, 0 ] );
	const info = zgels( 'no-transpose', 4, 2, 1, A, 1, 4, 0, B, 1, 4, 0, new Complex128Array( 200 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assertArrayClose( extractDoubles( B, 0, 4 ), tc.x, 1e-12, 'x' );
});

test( 'zgels: underdetermined_2x4, TRANS=N', function t() {

	const tc = underdetermined_2x4;
	const A = c128( [ 1, 1, 0, 0, 2, 0, 2, 1, 3, 1, 1, 0, 1, 0, 3, 1 ] );
	const B = c128( [ 10, 2, 5, 1, 0, 0, 0, 0 ] );
	const info = zgels( 'no-transpose', 2, 4, 1, A, 1, 2, 0, B, 1, 4, 0, new Complex128Array( 200 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assertArrayClose( extractDoubles( B, 0, 8 ), tc.x, 1e-12, 'x' );
});

test( 'zgels: square_3x3, TRANS=N', function t() {

	const tc = square_3x3;
	const A = c128( [ 5, 1, 0, 1, 0, 0, 0, 1, 5, 1, 0, 1, 0, 0, 0, 1, 5, 1 ] );
	const B = c128( [ 5, 2, 5, 3, 5, 2 ] );
	const info = zgels( 'no-transpose', 3, 3, 1, A, 1, 3, 0, B, 1, 3, 0, new Complex128Array( 200 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assertArrayClose( extractDoubles( B, 0, 6 ), tc.x, 1e-12, 'x' );
});

test( 'zgels: conjtrans_mge_n_minnorm, TRANS=C, M>=N', function t() {

	const tc = conjtrans_mge_n_minnorm;
	const A = c128( [ 2, 1, 1, 0, 1, 1, 0, 0, 1, 0, 2, 1, 1, 1, 1, 0 ] );
	const B = c128( [ 3, 1, 2, 0, 0, 0, 0, 0 ] );
	const info = zgels( 'conjugate-transpose', 4, 2, 1, A, 1, 4, 0, B, 1, 4, 0, new Complex128Array( 200 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assertArrayClose( extractDoubles( B, 0, 8 ), tc.x, 1e-12, 'x' );
});

test( 'zgels: conjtrans_mlt_n_ls, TRANS=C, M<N', function t() {

	const tc = conjtrans_mlt_n_ls;
	const A = c128( [ 1, 1, 1, 0, 2, 0, 2, 1, 3, 0, 1, 1 ] );
	const B = c128( [ 1, 0, 2, 1, 3, 0 ] );
	const info = zgels( 'conjugate-transpose', 2, 3, 1, A, 1, 2, 0, B, 1, 3, 0, new Complex128Array( 200 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assertArrayClose( extractDoubles( B, 0, 4 ), tc.x, 1e-12, 'x' );
});

test( 'zgels: multi_rhs_overdetermined, TRANS=N', function t() {

	const tc = multi_rhs_overdetermined;
	const A = c128( [ 2, 0, 0, 1, 1, 0, 1, 1, 1, 0, 2, 0, 1, 1, 0, 1 ] );
	const B = c128([
		3,
		0,
		2,
		1,
		2,
		0,
		1,
		1,
		5,
		1,
		4,
		0,
		3,
		1,
		2,
		0
	]);
	const info = zgels( 'no-transpose', 4, 2, 2, A, 1, 4, 0, B, 1, 4, 0, new Complex128Array( 200 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assertArrayClose( extractDoubles( B, 0, 4 ), tc.x1, 1e-12, 'x1' );
	assertArrayClose( extractDoubles( B, 4, 4 ), tc.x2, 1e-12, 'x2' );
});

test( 'zgels: n_zero quick return', function t() {

	const tc = n_zero;
	const A = c128( [ 1, 0 ] );
	const B = c128( [ 1, 0, 0, 0, 0, 0 ] );
	const info = zgels( 'no-transpose', 3, 0, 1, A, 1, 3, 0, B, 1, 3, 0, new Complex128Array( 200 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
});

test( 'zgels: m_zero quick return', function t() {

	const tc = m_zero;
	const A = c128( [ 0, 0 ] );
	const B = c128( [ 0, 0, 0, 0, 0, 0 ] );
	const info = zgels( 'no-transpose', 0, 3, 1, A, 1, 1, 0, B, 1, 3, 0, new Complex128Array( 200 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
});

test( 'zgels: nrhs_zero quick return', function t() {

	const tc = nrhs_zero;
	const A = c128( [ 1, 0, 0, 0, 0, 0, 1, 0 ] );
	const B = c128( [ 0, 0, 0, 0 ] );
	const info = zgels( 'no-transpose', 2, 2, 0, A, 1, 2, 0, B, 1, 2, 0, new Complex128Array( 200 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
});

test( 'zgels: zero matrix A returns zero solution', function t() {

	const A = c128( [ 0, 0, 0, 0, 0, 0, 0, 0 ] );
	const B = c128( [ 1, 2, 0, 0 ] );
	const info = zgels( 'no-transpose', 2, 2, 1, A, 1, 2, 0, B, 1, 2, 0, new Complex128Array( 200 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	const Bv = reinterpret( B, 0 );
	assert.equal( Bv[ 0 ], 0.0, 'B[0]' );
	assert.equal( Bv[ 1 ], 0.0, 'B[1]' );
});

test( 'zgels: tiny A triggers upscaling (iascl=1)', function t() {

	const tiny = 1e-310;
	const A = c128( [ tiny, 0, 0, 0, 0, 0, tiny, 0 ] );
	const B = c128( [ tiny, 0, 0, 0 ] );
	const info = zgels( 'no-transpose', 2, 2, 1, A, 1, 2, 0, B, 1, 2, 0, new Complex128Array( 200 ), 1, 0 ); // eslint-disable-line max-len
	assert.ok( info >= 0, 'info should be non-negative' );
});

test( 'zgels: huge A triggers downscaling (iascl=2)', function t() {

	const huge = 1e307;
	const A = c128( [ huge, 0, 0, 0, 0, 0, huge, 0 ] );
	const B = c128( [ huge, 0, 0, 0 ] );
	const info = zgels( 'no-transpose', 2, 2, 1, A, 1, 2, 0, B, 1, 2, 0, new Complex128Array( 200 ), 1, 0 ); // eslint-disable-line max-len
	assert.ok( info >= 0, 'info should be non-negative' );
});

test( 'zgels: tiny B triggers upscaling (ibscl=1)', function t() {

	const tiny = 1e-310;
	const tc = square_3x3;

	// The full 3x3 matrix of square_3x3 (nine elements), with B scaled by `tiny`:
	const A = c128( [ 5, 1, 0, 1, 0, 0, 0, 1, 5, 1, 0, 1, 0, 0, 0, 1, 5, 1 ] );
	const B = c128( [ 5 * tiny, 2 * tiny, 5 * tiny, 3 * tiny, 5 * tiny, 2 * tiny ] ); // eslint-disable-line max-len
	const info = zgels( 'no-transpose', 3, 3, 1, A, 1, 3, 0, B, 1, 3, 0, new Complex128Array( 200 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	const x = extractDoubles( B, 0, 6 );
	let i;
	for ( i = 0; i < 6; i++ ) {
		assert.ok( Math.abs( ( x[ i ] / tiny ) - tc.x[ i ] ) <= 1e-9, 'x[' + i + ']: expected ' + ( tc.x[ i ] * tiny ) + ', got ' + x[ i ] ); // eslint-disable-line max-len
	}
});

test( 'zgels: huge B triggers downscaling (ibscl=2)', function t() {

	const huge = 1e307;
	const tc = square_3x3;

	// The full 3x3 matrix of square_3x3 (nine elements), with B scaled by `huge`:
	const A = c128( [ 5, 1, 0, 1, 0, 0, 0, 1, 5, 1, 0, 1, 0, 0, 0, 1, 5, 1 ] );
	const B = c128( [ 5 * huge, 2 * huge, 5 * huge, 3 * huge, 5 * huge, 2 * huge ] ); // eslint-disable-line max-len
	const info = zgels( 'no-transpose', 3, 3, 1, A, 1, 3, 0, B, 1, 3, 0, new Complex128Array( 200 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0, 'info' );
	const x = extractDoubles( B, 0, 6 );
	let i;
	for ( i = 0; i < 6; i++ ) {
		assert.ok( Math.abs( ( x[ i ] / huge ) - tc.x[ i ] ) <= 1e-12, 'x[' + i + ']: expected ' + ( tc.x[ i ] * huge ) + ', got ' + x[ i ] ); // eslint-disable-line max-len
	}
});

test( 'zgels: overdetermined_6x3', function t() {

	const tc = overdetermined_6x3;
	const A = c128([
		10,
		1,
		1,
		0,
		1,
		0,
		0,
		1,
		1,
		0,
		0,
		0,
		1,
		0,
		10,
		1,
		1,
		0,
		1,
		0,
		0,
		1,
		0,
		0,
		1,
		0,
		1,
		0,
		10,
		1,
		1,
		0,
		1,
		0,
		0,
		1
	]);
	const B = c128( [ 15, 1, 24, 2, 33, 3, 5, 1, 5, 2, 0, 3 ] );
	const info = zgels( 'no-transpose', 6, 3, 1, A, 1, 6, 0, B, 1, 6, 0, new Complex128Array( 200 ), 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assertArrayClose( extractDoubles( B, 0, 6 ), tc.x, 1e-10, 'x' );
});

test( 'zgels: results do not depend on the offsets of A, B and WORK or the strides of A and B', function t() {
	const cases = [
		[ 'no-transpose', 4, 2, 1, [ 1, 1, 2, 1, 3, 0, 1, 3, 1, 2, 2, 1, 3, 1, 1, 0 ], [ 1, 1, 2, 0, 3, 1, 1, 0 ] ], // eslint-disable-line max-len
		[ 'no-transpose', 2, 4, 1, [ 1, 1, 0, 0, 2, 0, 2, 1, 3, 1, 1, 0, 1, 0, 3, 1 ], [ 10, 2, 5, 1, 0, 0, 0, 0 ] ], // eslint-disable-line max-len
		[ 'no-transpose', 3, 3, 1, [ 5, 1, 0, 1, 0, 0, 0, 1, 5, 1, 0, 1, 0, 0, 0, 1, 5, 1 ], [ 5, 2, 5, 3, 5, 2 ] ], // eslint-disable-line max-len
		[ 'conjugate-transpose', 4, 2, 1, [ 2, 1, 1, 0, 1, 1, 0, 0, 1, 0, 2, 1, 1, 1, 1, 0 ], [ 3, 1, 2, 0, 0, 0, 0, 0 ] ], // eslint-disable-line max-len
		[ 'conjugate-transpose', 2, 3, 1, [ 1, 1, 1, 0, 2, 0, 2, 1, 3, 0, 1, 1 ], [ 1, 0, 2, 1, 3, 0 ] ], // eslint-disable-line max-len
		[ 'no-transpose', 4, 2, 2, [ 2, 0, 0, 1, 1, 0, 1, 1, 1, 0, 2, 0, 1, 1, 0, 1 ], [ 3, 0, 2, 1, 2, 0, 1, 1, 5, 1, 4, 0, 3, 1, 2, 0 ] ] // eslint-disable-line max-len
	];
	const OFF = 5;
	const LW = 200;
	let ldb;
	let tc;
	let k;

	/**
	* Copies a dense column-major matrix into NaN-filled storage at offset `o` with element stride `s`.
	*
	* @private
	* @param {Array} d - interleaved re/im data
	* @param {integer} o - offset (complex elements)
	* @param {integer} s - element stride (complex elements)
	* @returns {Complex128Array} poisoned storage
	*/
	function place( d, o, s ) {
		const n = d.length / 2;
		const out = new Complex128Array( o + ( s * n ) + OFF );
		const v = reinterpret( out, 0 );
		let i;
		v.fill( NaN );
		for ( i = 0; i < n; i++ ) {
			v[ 2 * ( o + ( s * i ) ) ] = d[ 2 * i ];
			v[ ( 2 * ( o + ( s * i ) ) ) + 1 ] = d[ ( 2 * i ) + 1 ];
		}
		return out;
	}

	/**
	* Reads the dense column-major matrix back out of strided storage.
	*
	* @private
	* @param {Complex128Array} x - storage
	* @param {integer} n - number of complex elements
	* @param {integer} o - offset (complex elements)
	* @param {integer} s - element stride (complex elements)
	* @returns {Array} interleaved re/im data
	*/
	function gather( x, n, o, s ) {
		const v = reinterpret( x, 0 );
		const out = [];
		let i;
		for ( i = 0; i < n; i++ ) {
			out.push( v[ 2 * ( o + ( s * i ) ) ], v[ ( 2 * ( o + ( s * i ) ) ) + 1 ] );
		}
		return out;
	}

	/**
	* Runs one case with A and B at offset `o` and element stride `s`, and WORK at offset `ow`.
	*
	* @private
	* @param {integer} o - offset of A and B
	* @param {integer} s - element stride of A and B
	* @param {integer} ow - offset of WORK
	* @returns {Array} `[ info, A, B ]` in the dense layout
	*/
	function run( o, s, ow ) {
		const A = place( tc[ 4 ], o, s );
		const B = place( tc[ 5 ], o, s );
		const W = new Complex128Array( ow + LW );
		const lda = tc[ 1 ];
		reinterpret( W, 0 ).fill( NaN );
		const info = zgels( tc[ 0 ], tc[ 1 ], tc[ 2 ], tc[ 3 ], A, s, s * lda, o, B, s, s * ldb, o, W, 1, ow ); // eslint-disable-line max-len
		return [ info, gather( A, tc[ 4 ].length / 2, o, s ), gather( B, tc[ 5 ].length / 2, o, s ) ]; // eslint-disable-line max-len
	}

	for ( k = 0; k < cases.length; k++ ) {
		tc = cases[ k ];
		ldb = tc[ 5 ].length / 2 / tc[ 3 ];
		const expected = run( 0, 1, 0 );
		assert.deepStrictEqual( run( OFF, 1, 0 ), expected, 'case ' + k + ': offsets of A and B' );
		assert.deepStrictEqual( run( 0, 1, OFF ), expected, 'case ' + k + ': offset of WORK' );
		assert.deepStrictEqual( run( OFF, 2, OFF ), expected, 'case ' + k + ': all offsets, strides x2' );
		assert.ok( expected[ 2 ].every( Number.isFinite ), 'case ' + k + ': finite solution' );
	}
});

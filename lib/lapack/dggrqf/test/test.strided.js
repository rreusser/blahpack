/* eslint-disable no-restricted-syntax, no-mixed-operators, max-len */

/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dggrqf from './../lib/strided.js';
import { EXACT } from '../../../../test/harness/exact.js';

// FIXTURES //

import basic_3x3 from './fixtures/basic_3x3.json' with { type: 'json' };
import m_lt_n from './fixtures/m_lt_n.json' with { type: 'json' };
import m_gt_n from './fixtures/m_gt_n.json' with { type: 'json' };
import m_zero from './fixtures/m_zero.json' with { type: 'json' };
import m_one from './fixtures/m_one.json' with { type: 'json' };
import p_gt_n from './fixtures/p_gt_n.json' with { type: 'json' };
import main from './../lib/index.js';

// FUNCTIONS //

/**
* Asserts that an output matches its Fortran fixture: bit for bit in the reference-exact mode, normwise otherwise.
*
* @private
* @param {Array} actual - actual value
* @param {Array} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	if ( EXACT ) {
		assert.deepStrictEqual( Array.from( actual ), Array.from( expected ), msg );
		return;
	}
	// Normwise: dlarfg's dnrm2 keeps its own summation order (ticket 0133), so
	// entries at rounding level (mathematically zero) differ from the reference
	// by rounding, which only the array's scale can judge.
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

/**
* Builds a column-major flat array for an M-by-N matrix from row-major input values.
*
* @private
* @param {number} M - rows
* @param {number} N - columns
* @param {Array} rowMajorValues - values in row-major order
* @returns {Array} column-major flat array
*/
function colMajor( M, N, rowMajorValues ) {
	const out = [];
	let i, j;
	out.length = M * N;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			out[ (j * M) + i ] = rowMajorValues[ (i * N) + j ];
		}
	}
	return out;
}

/**
* Helper to call dggrqf.
*
* @private
* @param {number} M - number of rows of A
* @param {number} P - number of rows of B
* @param {number} N - number of columns
* @param {Array} aFlat - flat column-major A
* @param {Array} bFlat - flat column-major B
* @returns {Object} results
*/
function callDggrqf( M, P, N, aFlat, bFlat ) {
	const TAUA = new Float64Array( Math.min( M, N ) );
	const TAUB = new Float64Array( Math.min( P, N ) );
	const work = new Float64Array( Math.max( 1, M, P, N ) * 64 );
	const A = new Float64Array( aFlat );
	const B = new Float64Array( bFlat );

	const info = dggrqf( M, P, N, A, 1, M, 0, TAUA, 1, 0, B, 1, P, 0, TAUB, 1, 0, work, 1, 0 );
	return {
		'info': info,
		'A': Array.prototype.slice.call( A ),
		'TAUA': Array.prototype.slice.call( TAUA ),
		'B': Array.prototype.slice.call( B ),
		'TAUB': Array.prototype.slice.call( TAUB )
	};
}

// TESTS //

test( 'dggrqf: main export is a function', function t() {
	assert.strictEqual( typeof main, 'function' );
});

test( 'dggrqf: attached to the main export is an `strided` method', function t() { // eslint-disable-line max-len
	assert.strictEqual( typeof main.strided, 'function' );
});

test( 'dggrqf: basic_3x3', function t() {

	const tc = basic_3x3;
	const A = colMajor( 3, 3, [ 2, 1, 3, 1, 4, 2, 3, 2, 5 ] );
	const B = colMajor( 3, 3, [ 1, 2, 1, 3, 1, 2, 2, 3, 1 ] );
	const res = callDggrqf( 3, 3, 3, A, B );
	assert.equal( res.info, tc.info, 'info' );
	assertArrayClose( res.A, tc.A, 1e-14, 'A' );
	assertArrayClose( res.TAUA, tc.TAUA, 1e-14, 'TAUA' );
	assertArrayClose( res.B, tc.B, 1e-14, 'B' );
	assertArrayClose( res.TAUB, tc.TAUB, 1e-14, 'TAUB' );
});

test( 'dggrqf: m_lt_n', function t() {

	const tc = m_lt_n;
	const A = colMajor( 2, 4, [ 2, 1, 3, 1, 1, 4, 2, 3 ] );
	const B = colMajor( 3, 4, [ 1, 2, 1, 3, 3, 1, 2, 1, 2, 3, 1, 2 ] );
	const res = callDggrqf( 2, 3, 4, A, B );
	assert.equal( res.info, tc.info, 'info' );
	assertArrayClose( res.A, tc.A, 1e-14, 'A' );
	assertArrayClose( res.TAUA, tc.TAUA, 1e-14, 'TAUA' );
	assertArrayClose( res.B, tc.B, 1e-14, 'B' );
	assertArrayClose( res.TAUB, tc.TAUB, 1e-14, 'TAUB' );
});

test( 'dggrqf: m_gt_n', function t() {

	const tc = m_gt_n;
	const A = colMajor( 4, 3, [ 2, 1, 3, 1, 4, 2, 3, 2, 5, 1, 3, 1 ] );
	const B = colMajor( 3, 3, [ 1, 2, 1, 3, 1, 2, 2, 3, 1 ] );
	const res = callDggrqf( 4, 3, 3, A, B );
	assert.equal( res.info, tc.info, 'info' );
	assertArrayClose( res.A, tc.A, 1e-14, 'A' );
	assertArrayClose( res.TAUA, tc.TAUA, 1e-14, 'TAUA' );
	assertArrayClose( res.B, tc.B, 1e-14, 'B' );
	assertArrayClose( res.TAUB, tc.TAUB, 1e-14, 'TAUB' );
});

test( 'dggrqf: m_zero', function t() {

	const tc = m_zero;
	const TAUA = new Float64Array( 0 );
	const TAUB = new Float64Array( 0 );
	const B = new Float64Array( colMajor( 3, 3, [ 1, 2, 1, 3, 1, 2, 2, 3, 1 ] ) );
	const work = new Float64Array( Math.max( 1, 0, 3, 3 ) * 64 );
	const info = dggrqf( 0, 3, 3, new Float64Array( 0 ), 1, 0, 0, TAUA, 1, 0, B, 1, 3, 0, TAUB, 1, 0, work, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
});

test( 'dggrqf: m_one', function t() {

	const tc = m_one;
	const A = [ 5.0 ];
	const B = [ 3.0 ];
	const res = callDggrqf( 1, 1, 1, A, B );
	assert.equal( res.info, tc.info, 'info' );
	assertArrayClose( res.A, tc.A, 1e-14, 'A' );
	assertArrayClose( res.TAUA, tc.TAUA, 1e-14, 'TAUA' );
	assertArrayClose( res.B, tc.B, 1e-14, 'B' );
	assertArrayClose( res.TAUB, tc.TAUB, 1e-14, 'TAUB' );
});

test( 'dggrqf: p_gt_n', function t() {

	const tc = p_gt_n;
	const A = colMajor( 3, 3, [ 1, 2, 3, 4, 5, 6, 7, 8, 9 ] );
	const B = colMajor( 5, 3, [ 1, 0.5, 2, 0.5, 3, 1, 2, 1, 1, 1, 2, 0.5, 3, 1, 2 ] );
	const res = callDggrqf( 3, 5, 3, A, B );
	assert.equal( res.info, tc.info, 'info' );
	assertArrayClose( res.A, tc.A, 1e-14, 'A' );
	assertArrayClose( res.TAUA, tc.TAUA, 1e-14, 'TAUA' );
	assertArrayClose( res.B, tc.B, 1e-14, 'B' );
	assertArrayClose( res.TAUB, tc.TAUB, 1e-14, 'TAUB' );
});

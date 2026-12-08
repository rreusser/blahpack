// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import { EXACT } from '../../../../test/harness/exact.js';
import zpotrf from './../../zpotrf/lib/base.js';
import zpotrs from './../lib/strided.js';
const strided = zpotrs;

// FIXTURES //

import lower_single_rhs from './fixtures/lower_single_rhs.json' with { type: 'json' };
import upper_single_rhs from './fixtures/upper_single_rhs.json' with { type: 'json' };
import lower_multi_rhs from './fixtures/lower_multi_rhs.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import nrhs_zero from './fixtures/nrhs_zero.json' with { type: 'json' };
import one_by_one from './fixtures/one_by_one.json' with { type: 'json' };
import upper_multi_rhs_3 from './fixtures/upper_multi_rhs_3.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that a lower-triangular solve matches the reference: bit for bit in the reference-exact mode, normwise to `tol` otherwise.
*
* ## Notes
*
* -   With `uplo = 'lower'`, ZPOTRS solves with ZTRSM's (left, lower, conjugate-transpose) branch, which keeps its tiled summation order in the default mode (ticket 0133), so entries can differ from the reference in rounding there; only the array's scale can judge entries at rounding level.
*
* @private
* @param {Array} actual - actual values
* @param {Array} expected - expected values
* @param {number} tol - normwise tolerance in the default mode
* @param {string} msg - assertion message
*/
function assertLowerSolve( actual, expected, tol, msg ) {
	let scale;
	let i;
	if ( EXACT ) {
		assert.deepStrictEqual( actual, expected, msg );
		return;
	}
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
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

// TESTS //

test( 'zpotrs: lower_single_rhs', function t() {
	const tc = lower_single_rhs;
	// Hermitian positive definite 3x3: A = [10 3-i 1+2i; 3+i 8 2-i; 1-2i 2+i 6]
	const A = new Complex128Array( [
		10, 0, 3, 1, 1, -2,
		3, -1, 8, 0, 2, 1,
		1, 2, 2, -1, 6, 0
	] );
	const B = new Complex128Array( [ 1, 1, 2, -1, 3, 0.5 ] );
	zpotrf( 'lower', 3, A, 1, 3, 0 );
	const info = zpotrs( 'lower', 3, 1, A, 1, 3, 0, B, 1, 3, 0 );
	assert.equal( info, tc.info );
	assertLowerSolve( Array.from( reinterpret( B, 0 ) ), tc.x, 1e-14, 'x' );
});

test( 'zpotrs: upper_single_rhs', function t() {
	const tc = upper_single_rhs;
	const A = new Complex128Array( [
		10, 0, 3, 1, 1, -2,
		3, -1, 8, 0, 2, 1,
		1, 2, 2, -1, 6, 0
	] );
	const B = new Complex128Array( [ 1, 1, 2, -1, 3, 0.5 ] );
	zpotrf( 'upper', 3, A, 1, 3, 0 );
	const info = zpotrs( 'upper', 3, 1, A, 1, 3, 0, B, 1, 3, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( reinterpret( B, 0 ) ), tc.x, 'x' );
});

test( 'zpotrs: lower_multi_rhs', function t() {
	const tc = lower_multi_rhs;
	const A = new Complex128Array( [
		10, 0, 3, 1, 1, -2,
		3, -1, 8, 0, 2, 1,
		1, 2, 2, -1, 6, 0
	] );
	// B is 3x2 identity (col-major complex)
	const B = new Complex128Array( [
		1, 0, 0, 0, 0, 0,
		0, 0, 1, 0, 0, 0
	] );
	zpotrf( 'lower', 3, A, 1, 3, 0 );
	const info = zpotrs( 'lower', 3, 2, A, 1, 3, 0, B, 1, 3, 0 );
	assert.equal( info, tc.info );
	assertLowerSolve( Array.from( reinterpret( B, 0 ) ), tc.x, 1e-14, 'x' );
});

test( 'zpotrs: n_zero', function t() {
	const tc = n_zero;
	const A = new Complex128Array( 1 );
	const B = new Complex128Array( 1 );
	const info = zpotrs( 'lower', 0, 1, A, 1, 1, 0, B, 1, 1, 0 );
	assert.equal( info, tc.info );
});

test( 'zpotrs: nrhs_zero', function t() {
	const tc = nrhs_zero;
	const A = new Complex128Array( 9 );
	const B = new Complex128Array( 3 );
	const info = zpotrs( 'lower', 3, 0, A, 1, 3, 0, B, 1, 3, 0 );
	assert.equal( info, tc.info );
});

test( 'zpotrs: one_by_one', function t() {
	const tc = one_by_one;
	// L = (2,0), so A = L*L^H = (4,0). Pre-factored: L(1,1) = (2,0)
	const A = new Complex128Array( [ 2, 0 ] );
	const B = new Complex128Array( [ 6, 3 ] );
	const info = zpotrs( 'lower', 1, 1, A, 1, 1, 0, B, 1, 1, 0 );
	assert.equal( info, tc.info );
	assertLowerSolve( Array.from( reinterpret( B, 0 ) ), tc.x, 1e-14, 'x' );
});

test( 'zpotrs: upper_multi_rhs_3', function t() {
	const tc = upper_multi_rhs_3;
	const A = new Complex128Array( [
		10, 0, 3, 1, 1, -2,
		3, -1, 8, 0, 2, 1,
		1, 2, 2, -1, 6, 0
	] );
	// B = I (3x3 complex identity, col-major)
	const B = new Complex128Array( [
		1, 0, 0, 0, 0, 0,
		0, 0, 1, 0, 0, 0,
		0, 0, 0, 0, 1, 0
	] );
	zpotrf( 'upper', 3, A, 1, 3, 0 );
	const info = zpotrs( 'upper', 3, 3, A, 1, 3, 0, B, 1, 3, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( reinterpret( B, 0 ) ), tc.x, 'x' );
});

// strided validation tests

test( 'zpotrs: strided throws TypeError for invalid uplo', function t() {
	assert.throws( function() {
		strided( 'invalid', 3, 1, new Complex128Array( 9 ), 1, 3, 0, new Complex128Array( 3 ), 1, 3, 0 );
	}, TypeError );
});

test( 'zpotrs: strided throws RangeError for negative N', function t() {
	assert.throws( function() {
		strided( 'upper', -1, 1, new Complex128Array( 9 ), 1, 3, 0, new Complex128Array( 3 ), 1, 3, 0 );
	}, RangeError );
});

test( 'zpotrs: strided throws RangeError for negative NRHS', function t() {
	assert.throws( function() {
		strided( 'upper', 3, -1, new Complex128Array( 9 ), 1, 3, 0, new Complex128Array( 3 ), 1, 3, 0 );
	}, RangeError );
});

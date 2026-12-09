

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import { EXACT } from '../../../../test/harness/exact.js';
import zposv from './../lib/strided.js';

// FIXTURES //

import lower_3x3 from './fixtures/lower_3x3.json' with { type: 'json' };
import upper_3x3 from './fixtures/upper_3x3.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import identity from './fixtures/identity.json' with { type: 'json' };
import multi_rhs from './fixtures/multi_rhs.json' with { type: 'json' };
import nrhs_zero from './fixtures/nrhs_zero.json' with { type: 'json' };
import nrhs_zero_factors from './fixtures/nrhs_zero_factors.json' with { type: 'json' };

// FUNCTIONS //

function assertArrayClose( actual, expected, tol, msg ) {
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	// Normwise: entries at rounding level (mathematically zero) differ by
	// rounding, which only the array's scale can judge (ticket 0145).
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
* Asserts that a solve through ZTRSM's lower branches matches the reference: bit for bit in the reference-exact mode, normwise to `tol` otherwise.
*
* ## Notes
*
* -   With `uplo = 'lower'`, ZPOTRS solves with ZTRSM's (left, lower, conjugate-transpose) branch, which keeps its tiled summation order in the default mode (ticket 0133), so entries can differ from the reference in rounding there.
*
* @private
* @param {Array} actual - actual values
* @param {Array} expected - expected values
* @param {number} tol - normwise tolerance in the default mode
* @param {string} msg - assertion message
*/
function assertLowerSolve( actual, expected, tol, msg ) {
	if ( EXACT ) {
		assert.deepStrictEqual( actual, expected, msg );
		return;
	}
	assertArrayClose( actual, expected, tol, msg );
}

/**
* Computes complex matrix-vector product b = A*x (col-major).
* All arrays are Float64 interleaved [re, im, re, im, ...].
*/
function zmatmat( A, x, N, nrhs ) {
	const b = new Float64Array( 2 * N * nrhs );
	let are, aim, xre, xim, i, j, k;
	for ( j = 0; j < nrhs; j++ ) {
		for ( i = 0; i < N; i++ ) {
			for ( k = 0; k < N; k++ ) {
				are = A[ 2 * ( i + k * N ) ];
				aim = A[ 2 * ( i + k * N ) + 1 ];
				xre = x[ 2 * ( k + j * N ) ];
				xim = x[ 2 * ( k + j * N ) + 1 ];
				b[ 2 * ( i + j * N ) ] += are * xre - aim * xim;
				b[ 2 * ( i + j * N ) + 1 ] += are * xim + aim * xre;
			}
		}
	}
	return b;
}

// TESTS //

test( 'zposv: lower_3x3', function t() {

	const tc = lower_3x3;

	// Hermitian positive definite 3x3 (col-major):
	// A = [10  3-i  1+2i;  3+i  8  2-i;  1-2i  2+i  6]
	const A = new Complex128Array( [
		10.0, 0.0, 3.0, 1.0, 1.0, -2.0,
		3.0, -1.0, 8.0, 0.0, 2.0, 1.0,
		1.0, 2.0, 2.0, -1.0, 6.0, 0.0
	] );
	const Aorig = new Float64Array( reinterpret( A, 0 ) );

	const B = new Complex128Array( [ 1.0, 1.0, 2.0, -1.0, 3.0, 0.5 ] );
	const Borig = new Float64Array( reinterpret( B, 0 ) );

	const info = zposv( 'lower', 3, 1, A, 1, 3, 0, B, 1, 3, 0 );
	const view = reinterpret( B, 0 );

	assert.equal( info, tc.info, 'info' );
	assertLowerSolve( Array.from( view ), tc.x, 1e-13, 'x' );

	// Verify A_orig * x ≈ b_orig
	const AB = zmatmat( Aorig, Array.from( view ), 3, 1 );
	assertArrayClose( Array.from( AB ), Array.from( Borig ), 1e-13, 'A*x=b' );
});

test( 'zposv: upper_3x3', function t() {

	const tc = upper_3x3;

	// Same matrix, upper triangle
	const A = new Complex128Array( [
		10.0, 0.0, 3.0, 1.0, 1.0, -2.0,
		3.0, -1.0, 8.0, 0.0, 2.0, 1.0,
		1.0, 2.0, 2.0, -1.0, 6.0, 0.0
	] );
	const Aorig = new Float64Array( reinterpret( A, 0 ) );

	const B = new Complex128Array( [ 1.0, 1.0, 2.0, -1.0, 3.0, 0.5 ] );
	const Borig = new Float64Array( reinterpret( B, 0 ) );

	const info = zposv( 'upper', 3, 1, A, 1, 3, 0, B, 1, 3, 0 );
	const view = reinterpret( B, 0 );

	assert.equal( info, tc.info, 'info' );
	assert.deepStrictEqual( Array.from( view ), tc.x, 'x' );

	// Verify A_orig * x ≈ b_orig
	const AB = zmatmat( Aorig, Array.from( view ), 3, 1 );
	assertArrayClose( Array.from( AB ), Array.from( Borig ), 1e-13, 'A*x=b' );
});

test( 'zposv: not_posdef', function t() {


	// Not positive definite matrix
	const A = new Complex128Array( [
		1.0, 0.0, 2.0, 1.0, 3.0, 0.0,
		2.0, -1.0, 1.0, 0.0, 4.0, 0.0,
		3.0, 0.0, 4.0, 0.0, 1.0, 0.0
	] );
	const B = new Complex128Array( [ 1.0, 0.0, 1.0, 0.0, 1.0, 0.0 ] );

	const info = zposv( 'lower', 3, 1, A, 1, 3, 0, B, 1, 3, 0 );

	assert.ok( info > 0, 'info > 0 for non-positive-definite matrix' );
});

test( 'zposv: n_zero', function t() {

	const tc = n_zero;

	const A = new Complex128Array( 1 );
	const B = new Complex128Array( 1 );

	const info = zposv( 'lower', 0, 1, A, 1, 1, 0, B, 1, 1, 0 );

	assert.equal( info, tc.info, 'info' );
});

test( 'zposv: identity', function t() {

	const tc = identity;

	// 3x3 identity matrix (col-major)
	const A = new Complex128Array( 9 );
	const av = reinterpret( A, 0 );
	av[ 0 ] = 1.0;   // A(0,0) re
	av[ 8 ] = 1.0;   // A(1,1) re
	av[ 16 ] = 1.0;  // A(2,2) re

	const B = new Complex128Array( [ 3.0, 1.0, 5.0, -2.0, 7.0, 0.5 ] );

	const info = zposv( 'lower', 3, 1, A, 1, 3, 0, B, 1, 3, 0 );
	const view = reinterpret( B, 0 );

	assert.equal( info, tc.info, 'info' );
	assertLowerSolve( Array.from( view ), tc.x, 1e-14, 'x' );
});

test( 'zposv: multi_rhs', function t() {

	const tc = multi_rhs;

	// Same HPD matrix, 2 RHS columns
	const A = new Complex128Array( [
		10.0, 0.0, 3.0, 1.0, 1.0, -2.0,
		3.0, -1.0, 8.0, 0.0, 2.0, 1.0,
		1.0, 2.0, 2.0, -1.0, 6.0, 0.0
	] );
	const Aorig = new Float64Array( reinterpret( A, 0 ) );

	// B col-major: col1 = [1; 0; 0], col2 = [0; 1; 0]
	const B = new Complex128Array( [
		1.0, 0.0, 0.0, 0.0, 0.0, 0.0,
		0.0, 0.0, 1.0, 0.0, 0.0, 0.0
	] );
	const Borig = new Float64Array( reinterpret( B, 0 ) );

	const info = zposv( 'lower', 3, 2, A, 1, 3, 0, B, 1, 3, 0 );
	const view = reinterpret( B, 0 );

	assert.equal( info, tc.info, 'info' );
	assertLowerSolve( Array.from( view ), tc.x, 1e-13, 'x' );

	// Verify A_orig * X ≈ B_orig
	const AB = zmatmat( Aorig, Array.from( view ), 3, 2 );
	assertArrayClose( Array.from( AB ), Array.from( Borig ), 1e-13, 'A*X=B' );
});

test( 'zposv: nrhs_zero', function t() {

	const tc = nrhs_zero;

	const A = new Complex128Array( [ 4.0, 0.0 ] );
	const B = new Complex128Array( 1 );

	const info = zposv( 'lower', 1, 0, A, 1, 1, 0, B, 1, 1, 0 );

	assert.equal( info, tc.info, 'info' );
});

test( 'zposv: nrhs_zero_factors (NRHS = 0 still factors A, as the reference does)', function t() {
	const tc = nrhs_zero_factors;
	const A = new Complex128Array( [ 4.0, 0.0, -7.0, -7.0, 1.0, 1.0, 5.0, 0.0 ] );
	const B = new Complex128Array( 2 );
	let view;
	let i;

	const info = zposv( 'upper', 2, 0, A, 1, 2, 0, B, 1, 2, 0 );
	assert.equal( info, tc.info, 'info' );
	view = new Float64Array( A.buffer );
	assert.equal( view.length, tc.a.length, 'a length' );
	for ( i = 0; i < view.length; i++ ) {
		assert.ok( Math.abs( view[ i ] - tc.a[ i ] ) <= 1e-14 * ( ( tc.a[ i ] === 0.0 ) ? 1.0 : Math.abs( tc.a[ i ] ) ), 'a[' + i + ']: expected ' + tc.a[ i ] + ', got ' + view[ i ] );
	}
});

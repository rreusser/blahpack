/* eslint-disable no-restricted-syntax */

import test from 'node:test';
import dger from './../lib/strided.js';
import { assertReference } from '../../../../test/harness/exact.js';

// FIXTURES //

import basic from './fixtures/basic.json' with { type: 'json' };
import alpha_two from './fixtures/alpha_two.json' with { type: 'json' };
import add_existing from './fixtures/add_existing.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import stride_x from './fixtures/stride_x.json' with { type: 'json' };
import neg_stride_y from './fixtures/neg_stride_y.json' with { type: 'json' };
import zeroSkipInf from './fixtures/zero_skip_inf.json' with { type: 'json' };
import zeroSkipNan from './fixtures/zero_skip_nan.json' with { type: 'json' };
import zeroSkipSignedZero from './fixtures/zero_skip_signed_zero.json' with { type: 'json' };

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
	let relErr, i;
	for ( i = 0; i < expected.length; i++ ) {
		relErr = Math.abs( actual[ i ] - expected[ i ] ) / ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) ); // eslint-disable-line max-len
		if ( !( relErr <= tol ) ) {
			throw new Error( msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
		}
	}
}

// For col-major LDA=3, M=3, N=2: strideA1=1, strideA2=3
test( 'dger: basic 3x2', function t() {
	const tc = basic;
	const A = new Float64Array( 6 );
	const x = new Float64Array( [ 1, 2, 3 ] );
	const y = new Float64Array( [ 4, 5 ] );
	dger( 3, 2, 1.0, x, 1, 0, y, 1, 0, A, 1, 3, 0 );
	assertArrayClose( A, tc.A, 1e-14, 'A' );
});

test( 'dger: alpha=2', function t() {
	const tc = alpha_two;
	const A = new Float64Array( 6 );
	const x = new Float64Array( [ 1, 2, 3 ] );
	const y = new Float64Array( [ 4, 5 ] );
	dger( 3, 2, 2.0, x, 1, 0, y, 1, 0, A, 1, 3, 0 );
	assertArrayClose( A, tc.A, 1e-14, 'A' );
});

test( 'dger: add to existing', function t() {

	const tc = add_existing;
	const A = new Float64Array( 6 );
	A[ 0 ] = 10.0;
	A[ 4 ] = 20.0;
	const x = new Float64Array( [ 1, 2, 3 ] );
	const y = new Float64Array( [ 4, 5 ] );
	dger( 3, 2, 1.0, x, 1, 0, y, 1, 0, A, 1, 3, 0 );
	assertArrayClose( A, tc.A, 1e-14, 'A' );
});

test( 'dger: alpha=0', function t() {

	const tc = alpha_zero;
	const A = new Float64Array( 6 );
	A[ 0 ] = 99.0;
	const x = new Float64Array( [ 1, 2, 3 ] );
	const y = new Float64Array( [ 4, 5 ] );
	dger( 3, 2, 0.0, x, 1, 0, y, 1, 0, A, 1, 3, 0 );
	assertArrayClose( A, tc.A, 1e-14, 'A' );
});

test( 'dger: M=0', function t() {
	const A = new Float64Array( [ 99 ] );
	const x = new Float64Array( [ 1, 2, 3 ] );
	const y = new Float64Array( [ 4, 5 ] );
	dger( 0, 2, 1.0, x, 1, 0, y, 1, 0, A, 1, 1, 0 );

	// A should be unchanged
	if ( A[ 0 ] !== 99.0 ) {
		throw new Error( 'A changed when M=0' );
	}
});

test( 'dger: stride_x=2', function t() {
	const tc = stride_x;
	const A = new Float64Array( 6 );
	const x = new Float64Array( [ 1, 0, 2, 0, 3 ] );
	const y = new Float64Array( [ 4, 5 ] );
	dger( 3, 2, 1.0, x, 2, 0, y, 1, 0, A, 1, 3, 0 );
	assertArrayClose( A, tc.A, 1e-14, 'A' );
});

test( 'dger: negative stride y', function t() {
	const tc = neg_stride_y;
	const A = new Float64Array( 6 );
	const x = new Float64Array( [ 1, 2, 3 ] );
	const y = new Float64Array( [ 4, 5 ] );
	dger( 3, 2, 1.0, x, 1, 0, y, -1, 1, A, 1, 3, 0 );
	assertArrayClose( A, tc.A, 1e-14, 'A' );
});

// The blocked kernel selects a column or row traversal by stride magnitude
// and blocks the other dimension four wide, so both forms are reached by
// varying the layout. Sizes with remainders (9x7) exercise the four-wide main
// loops and the scalar tails; a zero in `y` exercises the preserved
// `y[j] !== 0` column guard.

/**
* Computes a reference rank-1 update with plain loops.
*
* @private
* @param {NonNegativeInteger} M - number of rows
* @param {NonNegativeInteger} N - number of columns
* @param {number} alpha - scalar
* @param {Float64Array} x - column vector
* @param {Float64Array} y - row vector
* @param {Float64Array} A - matrix to update (copied, not mutated)
* @param {integer} sa1 - stride of the first dimension of A
* @param {integer} sa2 - stride of the second dimension of A
* @returns {Float64Array} updated copy of A
*/
function naiveGer( M, N, alpha, x, y, A, sa1, sa2 ) { // eslint-disable-line max-params
	const out = new Float64Array( A );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			out[ ( i * sa1 ) + ( j * sa2 ) ] += x[ i ] * ( alpha * y[ j ] );
		}
	}
	return out;
}

test( 'dger: blocked paths, both layouts, tiles + remainders + zero guard', function t() {
	let expected, layout, shape, msg, sa1, sa2, A, x, y, M, N, i, w, q;
	const layouts = [ 'col', 'row' ];
	const shapes = [ [ 12, 8 ], [ 9, 7 ] ];

	for ( w = 0; w < layouts.length; w++ ) {
		for ( q = 0; q < shapes.length; q++ ) {
			layout = layouts[ w ];
			shape = shapes[ q ];
			M = shape[ 0 ];
			N = shape[ 1 ];
			sa1 = ( layout === 'col' ) ? 1 : N;
			sa2 = ( layout === 'col' ) ? M : 1;

			A = new Float64Array( M * N );
			for ( i = 0; i < M * N; i++ ) {
				A[ i ] = 0.5 * Math.sin( i + 1.0 );
			}
			x = new Float64Array( M );
			for ( i = 0; i < M; i++ ) {
				x[ i ] = Math.cos( i + 0.5 );
			}
			y = new Float64Array( N );
			for ( i = 0; i < N; i++ ) {
				y[ i ] = Math.sin( i + 0.25 );
			}
			y[ 1 ] = 0.0; // exercises the reference `y[j] !== 0` column guard

			expected = naiveGer( M, N, 0.7, x, y, A, sa1, sa2 );
			dger( M, N, 0.7, x, 1, 0, y, 1, 0, A, sa1, sa2, 0 );
			msg = layout + ' ' + M + 'x' + N;
			assertArrayClose( A, expected, 1.0e-13, msg );
		}
	}
});

// ZERO-SKIP CASES (ticket 0156) //

/**
* Returns a copy of a 6-by-6 matrix (`w` doubles per element) with its storage transposed.
*
* @private
* @param {Float64Array} A - matrix
* @param {integer} w - doubles per element
* @returns {Float64Array} transposed copy
*/
function zeroSkipTranspose( A, w ) {
	const out = new Float64Array( A.length );
	let i;
	let j;
	let k;
	for ( j = 0; j < 6; j++ ) {
		for ( i = 0; i < 6; i++ ) {
			for ( k = 0; k < w; k++ ) {
				out[ ( ( ( i * 6 ) + j ) * w ) + k ] = A[ ( ( i + ( j * 6 ) ) * w ) + k ];
			}
		}
	}
	return out;
}

/**
* Returns the inputs of a zero-skip case (as in `test/fortran/test_dger.f90`, `zs_dger`).
*
* @private
* @param {string} kind - `inf`, `nan` or `signed_zero`
* @returns {Object} `A` (column-major), `x`, `y`
*/
function zeroSkipInputs( kind ) {
	const A = new Float64Array( 36 );
	const x = new Float64Array( [ 1, -2, 3, 4, -5, 6 ] );
	const y = new Float64Array( [ 1, 0, 3, -4, 0, 6 ] );
	let k;
	for ( k = 0; k < 36; k++ ) {
		A[ k ] = 0.5 * ( k + 1 );
	}
	if ( kind === 'inf' ) {
		x[ 2 ] = Infinity;
	} else if ( kind === 'nan' ) {
		x[ 2 ] = NaN;
	} else {
		A.fill( -0.0 );
		y[ 4 ] = -0.0;
	}
	return { 'A': A, 'x': x, 'y': y };
}

test( 'dger: a zero y(j) skips column j as in the reference: inf (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'inf' );
	A = v.A;
	dger( 6, 6, 2.0, v.x, 1, 0, v.y, 1, 0, A, 1, 6, 0 );
	assertReference( A, zeroSkipInf.A, 'column-major' );
	v = zeroSkipInputs( 'inf' );
	A = zeroSkipTranspose( v.A, 1 );
	dger( 6, 6, 2.0, v.x, 1, 0, v.y, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( A, 1 ), zeroSkipInf.A, 'row-major' );
});

test( 'dger: a zero y(j) skips column j as in the reference: nan (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'nan' );
	A = v.A;
	dger( 6, 6, 2.0, v.x, 1, 0, v.y, 1, 0, A, 1, 6, 0 );
	assertReference( A, zeroSkipNan.A, 'column-major' );
	v = zeroSkipInputs( 'nan' );
	A = zeroSkipTranspose( v.A, 1 );
	dger( 6, 6, 2.0, v.x, 1, 0, v.y, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( A, 1 ), zeroSkipNan.A, 'row-major' );
});

test( 'dger: a zero y(j) skips column j as in the reference: signed_zero (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'signed_zero' );
	A = v.A;
	dger( 6, 6, 2.0, v.x, 1, 0, v.y, 1, 0, A, 1, 6, 0 );
	assertReference( A, zeroSkipSignedZero.A, 'column-major' );
	v = zeroSkipInputs( 'signed_zero' );
	A = zeroSkipTranspose( v.A, 1 );
	dger( 6, 6, 2.0, v.x, 1, 0, v.y, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( A, 1 ), zeroSkipSignedZero.A, 'row-major' );
});

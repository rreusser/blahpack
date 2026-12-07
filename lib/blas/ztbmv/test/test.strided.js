/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import ztbmv from './../lib/strided.js';

// FIXTURES //

import upper_no_trans_nonunit from './fixtures/upper_no_trans_nonunit.json' with { type: 'json' };
import upper_trans_nonunit from './fixtures/upper_trans_nonunit.json' with { type: 'json' };
import upper_conj_trans_nonunit from './fixtures/upper_conj_trans_nonunit.json' with { type: 'json' };
import upper_no_trans_unit from './fixtures/upper_no_trans_unit.json' with { type: 'json' };
import lower_no_trans_nonunit from './fixtures/lower_no_trans_nonunit.json' with { type: 'json' };
import lower_trans_nonunit from './fixtures/lower_trans_nonunit.json' with { type: 'json' };
import lower_conj_trans_nonunit from './fixtures/lower_conj_trans_nonunit.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import upper_stride_2 from './fixtures/upper_stride_2.json' with { type: 'json' };
import scalar from './fixtures/scalar.json' with { type: 'json' };
import lower_no_trans_unit from './fixtures/lower_no_trans_unit.json' with { type: 'json' };
import { assertReference } from '../../../../test/harness/exact.js';
import zero_skip_upper_inf from './fixtures/zero_skip_upper_inf.json' with { type: 'json' };
import zero_skip_upper_nan from './fixtures/zero_skip_upper_nan.json' with { type: 'json' };
import zero_skip_lower_inf from './fixtures/zero_skip_lower_inf.json' with { type: 'json' };
import zero_skip_lower_nan from './fixtures/zero_skip_lower_nan.json' with { type: 'json' };
import zero_skip_upper_signed_zeros from './fixtures/zero_skip_upper_signed_zeros.json' with { type: 'json' };
import zero_skip_lower_signed_zeros from './fixtures/zero_skip_lower_signed_zeros.json' with { type: 'json' };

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
* Creates the upper triangular band matrix A used in tests 1-4 and 9.
*
* 4x4 upper triangular band matrix with K=2, LDA=3
* Upper band storage:
*   Row 0 (2nd superdiag): *      *      a13    a24
*   Row 1 (1st superdiag): *      a12    a23    a34
*   Row 2 (diagonal):      a11    a22    a33    a44
*
* @private
* @returns {Complex128Array} band matrix
*/
function upperBandA() {
	const A = new Complex128Array( 12 );
	const av = reinterpret( A, 0 );
	// Column 0: a11 at row 2 => index 2
	av[ 4 ] = 2.0; av[ 5 ] = 1.0;     // a(3) = (2, 1) => a11
	// Column 1: a12 at row 1 => index 4, a22 at row 2 => index 5
	av[ 8 ] = 1.0; av[ 9 ] = 0.5;     // a(5) = (1, 0.5) => a12
	av[ 10 ] = 3.0; av[ 11 ] = -1.0;  // a(6) = (3, -1) => a22
	// Column 2: a13 at row 0 => index 6, a23 at row 1 => index 7, a33 at row 2 => index 8 // eslint-disable-line max-len
	av[ 12 ] = 4.0; av[ 13 ] = 2.0;   // a(7) = (4, 2) => a13
	av[ 14 ] = 5.0; av[ 15 ] = 0.0;   // a(8) = (5, 0) => a23
	av[ 16 ] = 6.0; av[ 17 ] = -0.5;  // a(9) = (6, -0.5) => a33
	// Column 3: a34 at row 1 => index 10, a44 at row 2 => index 11
	av[ 20 ] = 7.0; av[ 21 ] = 1.0;   // a(11) = (7, 1) => a34
	av[ 22 ] = 8.0; av[ 23 ] = -2.0;  // a(12) = (8, -2) => a44
	return A;
}

/**
* Creates the lower triangular band matrix A used in tests 5-7 and 11.
*
* 4x4 lower triangular band matrix with K=2, LDA=3
* Lower band storage:
*   Row 0 (diagonal):      a11    a22    a33    a44
*   Row 1 (1st subdiag):   a21    a32    a43    *
*   Row 2 (2nd subdiag):   a31    a42    *      *
*
* @private
* @returns {Complex128Array} band matrix
*/
function lowerBandA() {
	const A = new Complex128Array( 12 );
	const av = reinterpret( A, 0 );
	// Column 0: a11 at row 0, a21 at row 1, a31 at row 2
	av[ 0 ] = 2.0; av[ 1 ] = 1.0;     // a(1) = (2, 1) => a11
	av[ 2 ] = 1.0; av[ 3 ] = 0.5;     // a(2) = (1, 0.5) => a21
	av[ 4 ] = 4.0; av[ 5 ] = 2.0;     // a(3) = (4, 2) => a31
	// Column 1: a22 at row 0, a32 at row 1, a42 at row 2
	av[ 6 ] = 3.0; av[ 7 ] = -1.0;    // a(4) = (3, -1) => a22
	av[ 8 ] = 5.0; av[ 9 ] = 0.0;     // a(5) = (5, 0) => a32
	av[ 10 ] = 7.0; av[ 11 ] = 1.0;   // a(6) = (7, 1) => a42
	// Column 2: a33 at row 0, a43 at row 1
	av[ 12 ] = 6.0; av[ 13 ] = -0.5;  // a(7) = (6, -0.5) => a33
	av[ 14 ] = 8.0; av[ 15 ] = -2.0;  // a(8) = (8, -2) => a43
	// Column 3: a44 at row 0
	av[ 18 ] = 9.0; av[ 19 ] = 0.5;   // a(10) = (9, 0.5) => a44
	return A;
}

/**
* Creates the standard x vector: [(1,0), (2,1), (3,-1), (4,0.5)].
*
* @private
* @returns {Complex128Array} x vector
*/
function stdX(  ) {
		return new Complex128Array( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0, 4.0, 0.5 ] );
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

test( 'ztbmv is a function', function t() {
	assert.equal( typeof ztbmv, 'function' );
});

test( 'ztbmv: upper_no_trans_nonunit', function t() {

	const tc = upper_no_trans_nonunit;
	const A = upperBandA();
	const x = stdX();
	ztbmv( 'upper', 'no-transpose', 'non-unit', 4, 2, A, 1, 3, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
});

test( 'ztbmv: upper_trans_nonunit', function t() {

	const tc = upper_trans_nonunit;
	const A = upperBandA();
	const x = stdX();
	ztbmv( 'upper', 'transpose', 'non-unit', 4, 2, A, 1, 3, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
});

test( 'ztbmv: upper_conj_trans_nonunit', function t() {

	const tc = upper_conj_trans_nonunit;
	const A = upperBandA();
	const x = stdX();
	ztbmv( 'upper', 'conjugate-transpose', 'non-unit', 4, 2, A, 1, 3, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
});

test( 'ztbmv: upper_no_trans_unit', function t() {

	const tc = upper_no_trans_unit;
	const A = upperBandA();
	const x = stdX();
	ztbmv( 'upper', 'no-transpose', 'unit', 4, 2, A, 1, 3, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
});

test( 'ztbmv: lower_no_trans_nonunit', function t() {

	const tc = lower_no_trans_nonunit;
	const A = lowerBandA();
	const x = stdX();
	ztbmv( 'lower', 'no-transpose', 'non-unit', 4, 2, A, 1, 3, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
});

test( 'ztbmv: lower_trans_nonunit', function t() {

	const tc = lower_trans_nonunit;
	const A = lowerBandA();
	const x = stdX();
	ztbmv( 'lower', 'transpose', 'non-unit', 4, 2, A, 1, 3, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
});

test( 'ztbmv: lower_conj_trans_nonunit', function t() {

	const tc = lower_conj_trans_nonunit;
	const A = lowerBandA();
	const x = stdX();
	ztbmv( 'lower', 'conjugate-transpose', 'non-unit', 4, 2, A, 1, 3, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
});

test( 'ztbmv: n_zero', function t() {

	const tc = n_zero;
	const A = lowerBandA();
	const x = new Complex128Array( [ 99.0, 0.0 ] );
	ztbmv( 'upper', 'no-transpose', 'non-unit', 0, 2, A, 1, 3, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
});

test( 'ztbmv: upper_stride_2', function t() {
	let xv;

	const tc = upper_stride_2;
	const A = upperBandA();
	const x = new Complex128Array( 8 );
	xv = reinterpret( x, 0 );
	xv[ 0 ] = 1.0;
	xv[ 1 ] = 0.0;
	xv[ 4 ] = 2.0;
	xv[ 5 ] = 1.0;
	xv[ 8 ] = 3.0;
	xv[ 9 ] = -1.0;
	xv[ 12 ] = 4.0;
	xv[ 13 ] = 0.5;
	ztbmv( 'upper', 'no-transpose', 'non-unit', 4, 2, A, 1, 3, 0, x, 2, 0 );
	xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
});

test( 'ztbmv: scalar', function t() {
	let xv;

	const tc = scalar;
	const A = new Complex128Array( 1 );
	const x = new Complex128Array( 1 );
	const av = reinterpret( A, 0 );
	av[ 0 ] = 5.0;
	av[ 1 ] = 2.0;
	xv = reinterpret( x, 0 );
	xv[ 0 ] = 3.0;
	xv[ 1 ] = -1.0;
	ztbmv( 'upper', 'no-transpose', 'non-unit', 1, 0, A, 1, 1, 0, x, 1, 0 );
	xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
});

test( 'ztbmv: lower_no_trans_unit', function t() {

	const tc = lower_no_trans_unit;
	const A = lowerBandA();
	const x = stdX();
	ztbmv( 'lower', 'no-transpose', 'unit', 4, 2, A, 1, 3, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
});

test( 'ztbmv returns the x array', function t() {

	const A = upperBandA();
	const x = stdX();
	const result = ztbmv( 'upper', 'no-transpose', 'non-unit', 4, 2, A, 1, 3, 0, x, 1, 0 ); // eslint-disable-line max-len
	assert.equal( result, x );
});

test( 'ztbmv: N=0 returns x untouched', function t() {

	const A = upperBandA();
	const x = stdX();
	ztbmv( 'upper', 'no-transpose', 'non-unit', 0, 2, A, 1, 3, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0, 4.0, 0.5 ], 1e-14, 'x' ); // eslint-disable-line max-len
});

test( 'ztbmv: upper_trans_unit', function t() {

	const A = upperBandA();
	const x = stdX();
	ztbmv( 'upper', 'transpose', 'unit', 4, 2, A, 1, 3, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assert.ok( !Number.isNaN( xv[ 0 ] ), 'no NaN' );
	assert.ok( !Number.isNaN( xv[ 1 ] ), 'no NaN' );
});

test( 'ztbmv: upper_conj_trans_unit', function t() {

	const A = upperBandA();
	const x = stdX();
	ztbmv( 'upper', 'conjugate-transpose', 'unit', 4, 2, A, 1, 3, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assert.ok( !Number.isNaN( xv[ 0 ] ), 'no NaN' );
	assert.ok( !Number.isNaN( xv[ 1 ] ), 'no NaN' );
});

test( 'ztbmv: lower_trans_unit', function t() {

	const A = lowerBandA();
	const x = stdX();
	ztbmv( 'lower', 'transpose', 'unit', 4, 2, A, 1, 3, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assert.ok( !Number.isNaN( xv[ 0 ] ), 'no NaN' );
	assert.ok( !Number.isNaN( xv[ 1 ] ), 'no NaN' );
});

test( 'ztbmv: lower_conj_trans_unit', function t() {

	const A = lowerBandA();
	const x = stdX();
	ztbmv( 'lower', 'conjugate-transpose', 'unit', 4, 2, A, 1, 3, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assert.ok( !Number.isNaN( xv[ 0 ] ), 'no NaN' );
	assert.ok( !Number.isNaN( xv[ 1 ] ), 'no NaN' );
});

test( 'ztbmv: upper no-transpose with x all zeros', function t() {

	const A = upperBandA();
	const x = new Complex128Array( 4 );
	ztbmv( 'upper', 'no-transpose', 'non-unit', 4, 2, A, 1, 3, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), [ 0, 0, 0, 0, 0, 0, 0, 0 ], 1e-14, 'x' );
});

test( 'ztbmv: lower no-transpose with x all zeros', function t() {

	const A = lowerBandA();
	const x = new Complex128Array( 4 );
	ztbmv( 'lower', 'no-transpose', 'non-unit', 4, 2, A, 1, 3, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), [ 0, 0, 0, 0, 0, 0, 0, 0 ], 1e-14, 'x' );
});

test( 'ztbmv: with offsetX', function t() {
	let xv;

	const tc = upper_no_trans_nonunit;
	const A = upperBandA();
	const x = new Complex128Array( 6 );
	xv = reinterpret( x, 0 );
	xv[ 4 ] = 1.0;
	xv[ 5 ] = 0.0;
	xv[ 6 ] = 2.0;
	xv[ 7 ] = 1.0;
	xv[ 8 ] = 3.0;
	xv[ 9 ] = -1.0;
	xv[ 10 ] = 4.0;
	xv[ 11 ] = 0.5;
	ztbmv( 'upper', 'no-transpose', 'non-unit', 4, 2, A, 1, 3, 0, x, 1, 2 );
	xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ).slice( 4, 12 ), tc.x, 1e-14, 'x' );
});


// Reference zero skips (ticket 0156): the no-transpose branches skip column j when x(j) = (0,0), so a non-finite entry
// in that column (and its diagonal product) never reaches x, and no -0 in x is flipped to +0.

/**
* Runs `ztbmv` with no transpose on the triangle of a 3-by-3 column-major matrix and returns the doubles of `x`.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {string} diag - `'unit'` or `'non-unit'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {integer} incx - stride of `x`
* @param {Array<number>} af - full 3-by-3 matrix as interleaved (re, im) pairs, column-major
* @param {Array<number>} x0 - `N` complex vector entries as interleaved (re, im) pairs
* @returns {Float64Array} `x` after the call, gaps included
*/
function zeroSkipCase( uplo, diag, N, incx, af, x0 ) {
	let A, K, x, i, j, k;
	x = new Complex128Array( 1 + ( ( N - 1 ) * incx ) );
	reinterpret( x, 0 ).fill( 9.0 );
	for ( i = 0; i < N; i++ ) {
		reinterpret( x, 0 )[ 2 * i * incx ] = x0[ 2 * i ];
		reinterpret( x, 0 )[ ( 2 * i * incx ) + 1 ] = x0[ ( 2 * i ) + 1 ];
	}
	A = new Float64Array( 18 );
	K = N - 1;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			if ( uplo === 'upper' && i <= j && i >= j - K ) {
				k = ( K + i - j ) + ( 3 * j );
			} else if ( uplo === 'lower' && i >= j && i <= j + K ) {
				k = ( i - j ) + ( 3 * j );
			} else {
				continue;
			}
			A[ 2 * k ] = af[ 2 * ( i + ( 3 * j ) ) ];
			A[ ( 2 * k ) + 1 ] = af[ ( 2 * ( i + ( 3 * j ) ) ) + 1 ];
		}
	}
	ztbmv( uplo, 'no-transpose', diag, N, K, new Complex128Array( A.buffer ), 1, 3, 0, x, incx, 0 );
	return reinterpret( x, 0 );
}

/**
* Returns the 3-by-3 test matrix with a non-finite value `v` in column 2 (upper: row 1; lower: row 3).
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {number} v - non-finite off-diagonal value
* @param {Array<number>} d - diagonal entry of column 2 as (re, im)
* @returns {Array<number>} matrix as interleaved (re, im) pairs, column-major
*/
function zeroSkipMatrix( uplo, v, d ) {
	const af = new Array( 18 ).fill( 0.0 );
	if ( uplo === 'upper' ) {
		af.splice( 0, 2, 2.0, 1.0 ); // A(1,1)
		af.splice( 6, 2, v, 0.0 ); // A(1,2)
		af.splice( 12, 2, 1.0, -1.0 ); // A(1,3)
		af.splice( 16, 2, 4.0, 2.0 ); // A(3,3)
	} else {
		af.splice( 16, 2, 2.0, 1.0 ); // A(3,3)
		af.splice( 10, 2, v, 0.0 ); // A(3,2)
		af.splice( 4, 2, 1.0, -1.0 ); // A(3,1)
		af.splice( 0, 2, 4.0, 2.0 ); // A(1,1)
	}
	af.splice( 8, 2, d[ 0 ], d[ 1 ] ); // A(2,2)
	return af;
}

test( 'ztbmv: zero x(j) skips a non-finite column (upper, non-unit)', function t() {
	const out = zeroSkipCase( 'upper', 'non-unit', 3, 1, zeroSkipMatrix( 'upper', Infinity, [ Infinity, 1.0 ] ), [ 1.0, 2.0, 0.0, 0.0, 3.0, -1.0 ] );
	assertReference( out, zero_skip_upper_inf.x, 'x' );
});

test( 'ztbmv: zero x(j) skips a non-finite column (upper, unit, stride 2)', function t() {
	const out = zeroSkipCase( 'upper', 'unit', 3, 2, zeroSkipMatrix( 'upper', NaN, [ NaN, NaN ] ), [ 1.0, 2.0, 0.0, 0.0, 3.0, -1.0 ] );
	assertReference( out, zero_skip_upper_nan.x, 'x' );
});

test( 'ztbmv: zero x(j) skips a non-finite column (lower, non-unit)', function t() {
	const out = zeroSkipCase( 'lower', 'non-unit', 3, 1, zeroSkipMatrix( 'lower', Infinity, [ Infinity, 1.0 ] ), [ 3.0, -1.0, 0.0, 0.0, 1.0, 2.0 ] );
	assertReference( out, zero_skip_lower_inf.x, 'x' );
});

test( 'ztbmv: zero x(j) skips a non-finite column (lower, unit, stride 2)', function t() {
	const out = zeroSkipCase( 'lower', 'unit', 3, 2, zeroSkipMatrix( 'lower', NaN, [ NaN, NaN ] ), [ 3.0, -1.0, 0.0, 0.0, 1.0, 2.0 ] );
	assertReference( out, zero_skip_lower_nan.x, 'x' );
});

test( 'ztbmv: zero x(j) leaves signed zeros in x (upper)', function t() {
	const af = new Array( 18 ).fill( 0.0 );
	af.splice( 0, 2, 2.0, 1.0 );
	af.splice( 6, 2, -1.0, 0.5 );
	af.splice( 8, 2, 2.0, 1.0 );
	const out = zeroSkipCase( 'upper', 'non-unit', 2, 1, af, [ -0.0, -0.0, 0.0, 0.0 ] );
	assertReference( out, zero_skip_upper_signed_zeros.x, 'x' );
});

test( 'ztbmv: zero x(j) leaves signed zeros in x (lower)', function t() {
	const af = new Array( 18 ).fill( 0.0 );
	af.splice( 8, 2, 2.0, 1.0 );
	af.splice( 2, 2, -1.0, 0.5 );
	af.splice( 0, 2, 2.0, 1.0 );
	const out = zeroSkipCase( 'lower', 'non-unit', 2, 1, af, [ 0.0, 0.0, -0.0, -0.0 ] );
	assertReference( out, zero_skip_lower_signed_zeros.x, 'x' );
});

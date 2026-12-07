/* eslint-disable no-restricted-syntax */

/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import base from './../lib/strided.js';

// FIXTURES //

import upper_no_trans_nonunit from './fixtures/upper_no_trans_nonunit.json' with { type: 'json' };
import upper_trans_nonunit from './fixtures/upper_trans_nonunit.json' with { type: 'json' };
import upper_conj_trans_nonunit from './fixtures/upper_conj_trans_nonunit.json' with { type: 'json' };
import upper_no_trans_unit from './fixtures/upper_no_trans_unit.json' with { type: 'json' };
import lower_no_trans_nonunit from './fixtures/lower_no_trans_nonunit.json' with { type: 'json' };
import lower_trans_nonunit from './fixtures/lower_trans_nonunit.json' with { type: 'json' };
import lower_conj_trans_nonunit from './fixtures/lower_conj_trans_nonunit.json' with { type: 'json' };
import lower_no_trans_unit from './fixtures/lower_no_trans_unit.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import upper_stride_2 from './fixtures/upper_stride_2.json' with { type: 'json' };
import scalar from './fixtures/scalar.json' with { type: 'json' };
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
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= 1e-14, msg + ': expected ' + expected + ', got ' + actual ); // eslint-disable-line max-len
}

/**
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, msg ) {
	let i;
	assert.strictEqual( actual.length, expected.length, msg + ': length mismatch (' + actual.length + ' vs ' + expected.length + ')' ); // eslint-disable-line max-len
	for ( i = 0; i < expected.length; i += 1 ) {
		assertClose( actual[ i ], expected[ i ], msg + '[' + i + ']' );
	}
}

// Upper packed AP (4x4):
// [a11, a12, a22, a13, a23, a33, a14, a24, a34, a44]
// = [(2,1), (1,0.5), (3,-1), (4,2), (5,0), (6,-0.5), (7,1), (8,-2), (9,0.5), (10,-1)] // eslint-disable-line max-len
/**
* UpperAP.
*
* @private
* @returns {*} result
*/
function upperAP( ) {
	return new Complex128Array([
		2, 1, 1, 0.5, 3, -1, 4, 2, 5, 0, 6, -0.5, 7, 1, 8, -2, 9, 0.5, 10, -1
	]);
}

// Lower packed AP (4x4):
// [a11, a21, a31, a41, a22, a32, a42, a33, a43, a44]
// = [(2,1), (1,0.5), (4,2), (7,1), (3,-1), (5,0), (8,-2), (6,-0.5), (9,0.5), (10,-1)] // eslint-disable-line max-len
/**
* LowerAP.
*
* @private
* @returns {*} result
*/
function lowerAP( ) {
	return new Complex128Array([
		2, 1, 1, 0.5, 4, 2, 7, 1, 3, -1, 5, 0, 8, -2, 6, -0.5, 9, 0.5, 10, -1
	]);
}

// Input x vector (4 complex elements):
// [(1,0), (2,1), (3,-1), (4,0.5)]
/**
* InputX.
*
* @private
* @returns {*} result
*/
function inputX( ) {
	return new Complex128Array( [ 1, 0, 2, 1, 3, -1, 4, 0.5 ] );
}

// FUNCTIONS //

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

test( 'ztpmv: base is a function', function t() {
	assert.strictEqual( typeof base, 'function' );
});

test( 'ztpmv: upper, no-transpose, non-unit diagonal (N=4)', function t() {

	const tc = upper_no_trans_nonunit;
	const ap = upperAP();
	const x = inputX();
	const result = base( 'upper', 'no-transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 );
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'ztpmv: upper, transpose, non-unit diagonal (N=4)', function t() {

	const tc = upper_trans_nonunit;
	const ap = upperAP();
	const x = inputX();
	const result = base( 'upper', 'transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 );
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'ztpmv: upper, conjugate-transpose, non-unit diagonal (N=4)', function t() { // eslint-disable-line max-len

	const tc = upper_conj_trans_nonunit;
	const ap = upperAP();
	const x = inputX();
	const result = base( 'upper', 'conjugate-transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'ztpmv: upper, no-transpose, unit diagonal (N=4)', function t() {

	const tc = upper_no_trans_unit;
	const ap = upperAP();
	const x = inputX();
	const result = base( 'upper', 'no-transpose', 'unit', 4, ap, 1, 0, x, 1, 0 );
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'ztpmv: lower, no-transpose, non-unit diagonal (N=4)', function t() {

	const tc = lower_no_trans_nonunit;
	const ap = lowerAP();
	const x = inputX();
	const result = base( 'lower', 'no-transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 );
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'ztpmv: lower, transpose, non-unit diagonal (N=4)', function t() {

	const tc = lower_trans_nonunit;
	const ap = lowerAP();
	const x = inputX();
	const result = base( 'lower', 'transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 );
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'ztpmv: lower, conjugate-transpose, non-unit diagonal (N=4)', function t() { // eslint-disable-line max-len

	const tc = lower_conj_trans_nonunit;
	const ap = lowerAP();
	const x = inputX();
	const result = base( 'lower', 'conjugate-transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'ztpmv: lower, no-transpose, unit diagonal (N=4)', function t() {

	const tc = lower_no_trans_unit;
	const ap = lowerAP();
	const x = inputX();
	const result = base( 'lower', 'no-transpose', 'unit', 4, ap, 1, 0, x, 1, 0 );
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'ztpmv: N=0 quick return', function t() {

	const tc = n_zero;
	const ap = upperAP();
	const x = new Complex128Array( [ 99, 0 ] );
	const result = base( 'upper', 'no-transpose', 'non-unit', 0, ap, 1, 0, x, 1, 0 );
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'ztpmv: upper, no-transpose, non-unit, strideX=2 (N=4)', function t() {

	const tc = upper_stride_2;
	const ap = upperAP();
	const x = new Complex128Array( [ 1, 0, 0, 0, 2, 1, 0, 0, 3, -1, 0, 0, 4, 0.5, 0, 0 ] ); // eslint-disable-line max-len
	const result = base( 'upper', 'no-transpose', 'non-unit', 4, ap, 1, 0, x, 2, 0 );
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'ztpmv: N=1, scalar case', function t() {

	const tc = scalar;
	const ap = new Complex128Array( [ 5, 2 ] );
	const x = new Complex128Array( [ 3, -1 ] );
	const result = base( 'upper', 'no-transpose', 'non-unit', 1, ap, 1, 0, x, 1, 0 );
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'ztpmv: upper, transpose, unit diagonal (N=4)', function t() {

	const ap = upperAP();
	const x = inputX();
	base( 'upper', 'transpose', 'unit', 4, ap, 1, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assert.ok( !Number.isNaN( xv[ 0 ] ), 'result should not be NaN' );
	assert.ok( !Number.isNaN( xv[ 1 ] ), 'result should not be NaN' );
});

test( 'ztpmv: lower, transpose, unit diagonal (N=4)', function t() {

	const ap = lowerAP();
	const x = inputX();
	base( 'lower', 'transpose', 'unit', 4, ap, 1, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assert.ok( !Number.isNaN( xv[ 0 ] ), 'result should not be NaN' );
	assert.ok( !Number.isNaN( xv[ 6 ] ), 'result should not be NaN' );
});

test( 'ztpmv: upper, conjugate-transpose, unit diagonal (N=4)', function t() {

	const ap = upperAP();
	const x = inputX();
	base( 'upper', 'conjugate-transpose', 'unit', 4, ap, 1, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assert.ok( !Number.isNaN( xv[ 0 ] ), 'result should not be NaN' );
	assert.ok( !Number.isNaN( xv[ 1 ] ), 'result should not be NaN' );
});

test( 'ztpmv: lower, conjugate-transpose, unit diagonal (N=4)', function t() {

	const ap = lowerAP();
	const x = inputX();
	base( 'lower', 'conjugate-transpose', 'unit', 4, ap, 1, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assert.ok( !Number.isNaN( xv[ 0 ] ), 'result should not be NaN' );
	assert.ok( !Number.isNaN( xv[ 6 ] ), 'result should not be NaN' );
});

test( 'ztpmv: x with all zeros returns zeros (upper, no-transpose)', function t() { // eslint-disable-line max-len
	let i;

	const ap = upperAP();
	const x = new Complex128Array( [ 0, 0, 0, 0, 0, 0, 0, 0 ] );
	base( 'upper', 'no-transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	for ( i = 0; i < 8; i += 1 ) {
		assert.strictEqual( xv[ i ], 0.0, 'x[' + i + '] should be zero' );
	}
});

test( 'ztpmv: x with all zeros returns zeros (lower, no-transpose)', function t() { // eslint-disable-line max-len
	let i;

	const ap = lowerAP();
	const x = new Complex128Array( [ 0, 0, 0, 0, 0, 0, 0, 0 ] );
	base( 'lower', 'no-transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	for ( i = 0; i < 8; i += 1 ) {
		assert.strictEqual( xv[ i ], 0.0, 'x[' + i + '] should be zero' );
	}
});

test( 'ztpmv: lower, no-transpose, stride 2 (N=4)', function t() {

	const ap = lowerAP();
	const x = new Complex128Array( [ 1, 0, 0, 0, 2, 1, 0, 0, 3, -1, 0, 0, 4, 0.5, 0, 0 ] ); // eslint-disable-line max-len
	base( 'lower', 'no-transpose', 'non-unit', 4, ap, 1, 0, x, 2, 0 );
	const xv = reinterpret( x, 0 );
	assert.ok( !Number.isNaN( xv[ 0 ] ), 'x[0] should not be NaN' );
	assert.ok( !Number.isNaN( xv[ 4 ] ), 'x[4] should not be NaN' );
});

test( 'ztpmv: upper, transpose, stride 2 (N=4)', function t() {

	const ap = upperAP();
	const x = new Complex128Array( [ 1, 0, 0, 0, 2, 1, 0, 0, 3, -1, 0, 0, 4, 0.5, 0, 0 ] ); // eslint-disable-line max-len
	base( 'upper', 'transpose', 'non-unit', 4, ap, 1, 0, x, 2, 0 );
	const xv = reinterpret( x, 0 );
	assert.ok( !Number.isNaN( xv[ 0 ] ), 'x[0] should not be NaN' );
});

test( 'ztpmv: lower, conjugate-transpose, stride 2 (N=4)', function t() {

	const ap = lowerAP();
	const x = new Complex128Array( [ 1, 0, 0, 0, 2, 1, 0, 0, 3, -1, 0, 0, 4, 0.5, 0, 0 ] ); // eslint-disable-line max-len
	base( 'lower', 'conjugate-transpose', 'non-unit', 4, ap, 1, 0, x, 2, 0 );
	const xv = reinterpret( x, 0 );
	assert.ok( !Number.isNaN( xv[ 0 ] ), 'x[0] should not be NaN' );
});

test( 'ztpmv: with offsetAP and offsetX', function t() {

	const ap = new Complex128Array([
		99,
		99,
		99,
		99,
		5,
		2,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0
	]);
	const x = new Complex128Array( [ 99, 99, 3, -1 ] );
	const result = base( 'upper', 'no-transpose', 'non-unit', 1, ap, 1, 2, x, 1, 1 );
	assert.strictEqual( result, x );
	const xv = reinterpret( x, 0 );
	assertClose( xv[ 2 ], 17.0, 'x real' );
	assertClose( xv[ 3 ], 1.0, 'x imag' );
});


// Reference zero skips (ticket 0156): the no-transpose branches skip column j when x(j) = (0,0), so a non-finite entry
// in that column (and its diagonal product) never reaches x, and no -0 in x is flipped to +0.

/**
* Runs `ztpmv` with no transpose on the triangle of a 3-by-3 column-major matrix and returns the doubles of `x`.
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
	let A, x, i, j, k;
	x = new Complex128Array( 1 + ( ( N - 1 ) * incx ) );
	reinterpret( x, 0 ).fill( 9.0 );
	for ( i = 0; i < N; i++ ) {
		reinterpret( x, 0 )[ 2 * i * incx ] = x0[ 2 * i ];
		reinterpret( x, 0 )[ ( 2 * i * incx ) + 1 ] = x0[ ( 2 * i ) + 1 ];
	}
	A = new Float64Array( 12 );
	k = 0;
	for ( j = 0; j < N; j++ ) {
		for ( i = ( uplo === 'upper' ) ? 0 : j; i < ( ( uplo === 'upper' ) ? j + 1 : N ); i++ ) {
			A[ 2 * k ] = af[ 2 * ( i + ( 3 * j ) ) ];
			A[ ( 2 * k ) + 1 ] = af[ ( 2 * ( i + ( 3 * j ) ) ) + 1 ];
			k += 1;
		}
	}
	base( uplo, 'no-transpose', diag, N, new Complex128Array( A.buffer ), 1, 0, x, incx, 0 );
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

test( 'ztpmv: zero x(j) skips a non-finite column (upper, non-unit)', function t() {
	const out = zeroSkipCase( 'upper', 'non-unit', 3, 1, zeroSkipMatrix( 'upper', Infinity, [ Infinity, 1.0 ] ), [ 1.0, 2.0, 0.0, 0.0, 3.0, -1.0 ] );
	assertReference( out, zero_skip_upper_inf.x, 'x' );
});

test( 'ztpmv: zero x(j) skips a non-finite column (upper, unit, stride 2)', function t() {
	const out = zeroSkipCase( 'upper', 'unit', 3, 2, zeroSkipMatrix( 'upper', NaN, [ NaN, NaN ] ), [ 1.0, 2.0, 0.0, 0.0, 3.0, -1.0 ] );
	assertReference( out, zero_skip_upper_nan.x, 'x' );
});

test( 'ztpmv: zero x(j) skips a non-finite column (lower, non-unit)', function t() {
	const out = zeroSkipCase( 'lower', 'non-unit', 3, 1, zeroSkipMatrix( 'lower', Infinity, [ Infinity, 1.0 ] ), [ 3.0, -1.0, 0.0, 0.0, 1.0, 2.0 ] );
	assertReference( out, zero_skip_lower_inf.x, 'x' );
});

test( 'ztpmv: zero x(j) skips a non-finite column (lower, unit, stride 2)', function t() {
	const out = zeroSkipCase( 'lower', 'unit', 3, 2, zeroSkipMatrix( 'lower', NaN, [ NaN, NaN ] ), [ 3.0, -1.0, 0.0, 0.0, 1.0, 2.0 ] );
	assertReference( out, zero_skip_lower_nan.x, 'x' );
});

test( 'ztpmv: zero x(j) leaves signed zeros in x (upper)', function t() {
	const af = new Array( 18 ).fill( 0.0 );
	af.splice( 0, 2, 2.0, 1.0 );
	af.splice( 6, 2, -1.0, 0.5 );
	af.splice( 8, 2, 2.0, 1.0 );
	const out = zeroSkipCase( 'upper', 'non-unit', 2, 1, af, [ -0.0, -0.0, 0.0, 0.0 ] );
	assertReference( out, zero_skip_upper_signed_zeros.x, 'x' );
});

test( 'ztpmv: zero x(j) leaves signed zeros in x (lower)', function t() {
	const af = new Array( 18 ).fill( 0.0 );
	af.splice( 8, 2, 2.0, 1.0 );
	af.splice( 2, 2, -1.0, 0.5 );
	af.splice( 0, 2, 2.0, 1.0 );
	const out = zeroSkipCase( 'lower', 'non-unit', 2, 1, af, [ 0.0, 0.0, -0.0, -0.0 ] );
	assertReference( out, zero_skip_lower_signed_zeros.x, 'x' );
});

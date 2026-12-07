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
import ztrmv from './../lib/index.js';
import base from './../lib/strided.js';
const strided = base;

// FIXTURES //

import ztrmv_upper_no_trans from './fixtures/ztrmv_upper_no_trans.json' with { type: 'json' };
import ztrmv_lower_no_trans from './fixtures/ztrmv_lower_no_trans.json' with { type: 'json' };
import ztrmv_unit_diag from './fixtures/ztrmv_unit_diag.json' with { type: 'json' };
import ztrmv_upper_trans from './fixtures/ztrmv_upper_trans.json' with { type: 'json' };
import ztrmv_upper_conjtrans from './fixtures/ztrmv_upper_conjtrans.json' with { type: 'json' };
import ztrmv_n_zero from './fixtures/ztrmv_n_zero.json' with { type: 'json' };
import ztrmv_n_one from './fixtures/ztrmv_n_one.json' with { type: 'json' };
import ztrmv_stride from './fixtures/ztrmv_stride.json' with { type: 'json' };
import ztrmv_lower_conjtrans from './fixtures/ztrmv_lower_conjtrans.json' with { type: 'json' };
import ztrmv_lower_trans from './fixtures/ztrmv_lower_trans.json' with { type: 'json' };
import { assertReference } from '../../../../test/harness/exact.js';
import zero_skip_upper_inf from './fixtures/ztrmv_zero_skip_upper_inf.json' with { type: 'json' };
import zero_skip_upper_nan from './fixtures/ztrmv_zero_skip_upper_nan.json' with { type: 'json' };
import zero_skip_lower_inf from './fixtures/ztrmv_zero_skip_lower_inf.json' with { type: 'json' };
import zero_skip_lower_nan from './fixtures/ztrmv_zero_skip_lower_nan.json' with { type: 'json' };
import zero_skip_upper_signed_zeros from './fixtures/ztrmv_zero_skip_upper_signed_zeros.json' with { type: 'json' };
import zero_skip_lower_signed_zeros from './fixtures/ztrmv_zero_skip_lower_signed_zeros.json' with { type: 'json' };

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
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], msg + '[' + i + ']' );
	}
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

test( 'ztrmv: main export is a function', function t() {
	assert.strictEqual( typeof ztrmv, 'function' );
});

test( 'ztrmv: attached to the main export is an `strided` method', function t() { // eslint-disable-line max-len
	assert.strictEqual( typeof ztrmv.strided, 'function' );
});

test( 'ztrmv: upper triangular, no transpose, non-unit diagonal (N=2)', function t() { // eslint-disable-line max-len

	const tc = ztrmv_upper_no_trans;
	const A = new Complex128Array( [ 2, 1, 0, 0, 3, 1, 4, 2 ] );
	const x = new Complex128Array( [ 1, 0, 1, 1 ] );
	const result = base( 'upper', 'no-transpose', 'non-unit', 2, A, 1, 2, 0, x, 1, 0 );
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'ztrmv: lower triangular, no transpose, non-unit diagonal (N=2)', function t() { // eslint-disable-line max-len

	const tc = ztrmv_lower_no_trans;
	const A = new Complex128Array( [ 2, 1, 3, 1, 0, 0, 4, 2 ] );
	const x = new Complex128Array( [ 1, 0, 1, 1 ] );
	const result = base( 'lower', 'no-transpose', 'non-unit', 2, A, 1, 2, 0, x, 1, 0 );
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'ztrmv: upper triangular, unit diagonal (N=2)', function t() {

	const tc = ztrmv_unit_diag;
	const A = new Complex128Array( [ 99, 99, 0, 0, 3, 1, 99, 99 ] );
	const x = new Complex128Array( [ 1, 0, 1, 1 ] );
	const result = base( 'upper', 'no-transpose', 'unit', 2, A, 1, 2, 0, x, 1, 0 );
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'ztrmv: upper triangular, transpose (A^T), non-unit (N=2)', function t() {

	const tc = ztrmv_upper_trans;
	const A = new Complex128Array( [ 2, 1, 0, 0, 3, 1, 4, 2 ] );
	const x = new Complex128Array( [ 1, 0, 1, 1 ] );
	const result = base( 'upper', 'transpose', 'non-unit', 2, A, 1, 2, 0, x, 1, 0 );
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'ztrmv: upper triangular, conjugate transpose (A^H), non-unit (N=2)', function t() { // eslint-disable-line max-len

	const tc = ztrmv_upper_conjtrans;
	const A = new Complex128Array( [ 2, 1, 0, 0, 3, 1, 4, 2 ] );
	const x = new Complex128Array( [ 1, 0, 1, 1 ] );
	const result = base( 'upper', 'conjugate-transpose', 'non-unit', 2, A, 1, 2, 0, x, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'ztrmv: N=0 quick return', function t() {

	const tc = ztrmv_n_zero;
	const A = new Complex128Array( [ 1, 0 ] );
	const x = new Complex128Array( [ 5, 5 ] );
	const result = base( 'upper', 'no-transpose', 'non-unit', 0, A, 1, 1, 0, x, 1, 0 );
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'ztrmv: N=1, upper, non-unit', function t() {

	const tc = ztrmv_n_one;
	const A = new Complex128Array( [ 3, 2 ] );
	const x = new Complex128Array( [ 2, 1 ] );
	const result = base( 'upper', 'no-transpose', 'non-unit', 1, A, 1, 1, 0, x, 1, 0 );
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'ztrmv: non-unit stride (strideX=2), upper, no transpose (N=2)', function t() { // eslint-disable-line max-len

	const tc = ztrmv_stride;
	const A = new Complex128Array( [ 2, 0, 0, 0, 1, 1, 3, 0 ] );
	const x = new Complex128Array( [ 1, 0, 99, 99, 0, 1 ] );
	const result = base( 'upper', 'no-transpose', 'non-unit', 2, A, 1, 2, 0, x, 2, 0 );
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'ztrmv: lower, conjugate transpose, non-unit (N=3)', function t() {

	const tc = ztrmv_lower_conjtrans;
	const A = new Complex128Array([
		1,
		1,
		2,
		1,
		3,
		1,
		0,
		0,
		4,
		2,
		5,
		2,
		0,
		0,
		0,
		0,
		6,
		3
	]);
	const x = new Complex128Array( [ 1, 0, 0, 1, 1, 1 ] );
	const result = base( 'lower', 'conjugate-transpose', 'non-unit', 3, A, 1, 3, 0, x, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'ztrmv: lower, transpose (no conjugate), non-unit (N=3)', function t() {

	const tc = ztrmv_lower_trans;
	const A = new Complex128Array([
		1,
		1,
		2,
		1,
		3,
		1,
		0,
		0,
		4,
		2,
		5,
		2,
		0,
		0,
		0,
		0,
		6,
		3
	]);
	const x = new Complex128Array( [ 1, 0, 0, 1, 1, 1 ] );
	const result = base( 'lower', 'transpose', 'non-unit', 3, A, 1, 3, 0, x, 1, 0 );
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 'x' );
});

// NDARRAY VALIDATION TESTS //

test( 'strided: throws TypeError for invalid uplo', function t() {
	const A = new Complex128Array( [ 2, 1, 0, 0, 3, 1, 4, 2 ] );
	const x = new Complex128Array( [ 1, 0, 1, 1 ] );
	assert.throws( function f() {
		strided( 'foo', 'no-transpose', 'non-unit', 2, A, 1, 2, 0, x, 1, 0 );
	}, TypeError );
});

test( 'strided: throws TypeError for invalid trans', function t() {
	const A = new Complex128Array( [ 2, 1, 0, 0, 3, 1, 4, 2 ] );
	const x = new Complex128Array( [ 1, 0, 1, 1 ] );
	assert.throws( function f() {
		strided( 'upper', 'foo', 'non-unit', 2, A, 1, 2, 0, x, 1, 0 );
	}, TypeError );
});

test( 'strided: throws TypeError for invalid diag', function t() {
	const A = new Complex128Array( [ 2, 1, 0, 0, 3, 1, 4, 2 ] );
	const x = new Complex128Array( [ 1, 0, 1, 1 ] );
	assert.throws( function f() {
		strided( 'upper', 'no-transpose', 'foo', 2, A, 1, 2, 0, x, 1, 0 );
	}, TypeError );
});

test( 'strided: throws RangeError for negative N', function t() {
	const A = new Complex128Array( [ 2, 1, 0, 0, 3, 1, 4, 2 ] );
	const x = new Complex128Array( [ 1, 0, 1, 1 ] );
	assert.throws( function f() {
		strided( 'upper', 'no-transpose', 'non-unit', -1, A, 1, 2, 0, x, 1, 0 );
	}, RangeError );
});

test( 'strided: throws RangeError for strideX=0', function t() {
	const A = new Complex128Array( [ 2, 1, 0, 0, 3, 1, 4, 2 ] );
	const x = new Complex128Array( [ 1, 0, 1, 1 ] );
	assert.throws( function f() {
		strided( 'upper', 'no-transpose', 'non-unit', 2, A, 1, 2, 0, x, 0, 0 );
	}, RangeError );
});

test( 'strided: N=0 early return', function t() {

	const A = new Complex128Array( [ 1, 0 ] );
	const x = new Complex128Array( [ 5, 5 ] );
	const out = strided( 'upper', 'no-transpose', 'non-unit', 0, A, 1, 1, 0, x, 1, 0 );
	assert.strictEqual( out, x );
	const xv = reinterpret( x, 0 );
	assert.strictEqual( xv[ 0 ], 5 );
	assert.strictEqual( xv[ 1 ], 5 );
});


// Reference zero skips (ticket 0156): the no-transpose branches skip column j when x(j) = (0,0), so a non-finite entry
// in that column (and its diagonal product) never reaches x, and no -0 in x is flipped to +0.

/**
* Runs `ztrmv` with no transpose on the triangle of a 3-by-3 column-major matrix and returns the doubles of `x`.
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
	let A, x, i;
	x = new Complex128Array( 1 + ( ( N - 1 ) * incx ) );
	reinterpret( x, 0 ).fill( 9.0 );
	for ( i = 0; i < N; i++ ) {
		reinterpret( x, 0 )[ 2 * i * incx ] = x0[ 2 * i ];
		reinterpret( x, 0 )[ ( 2 * i * incx ) + 1 ] = x0[ ( 2 * i ) + 1 ];
	}
	A = new Complex128Array( af );
	base( uplo, 'no-transpose', diag, N, A, 1, 3, 0, x, incx, 0 );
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

test( 'ztrmv: zero x(j) skips a non-finite column (upper, non-unit)', function t() {
	const out = zeroSkipCase( 'upper', 'non-unit', 3, 1, zeroSkipMatrix( 'upper', Infinity, [ Infinity, 1.0 ] ), [ 1.0, 2.0, 0.0, 0.0, 3.0, -1.0 ] );
	assertReference( out, zero_skip_upper_inf.x, 'x' );
});

test( 'ztrmv: zero x(j) skips a non-finite column (upper, unit, stride 2)', function t() {
	const out = zeroSkipCase( 'upper', 'unit', 3, 2, zeroSkipMatrix( 'upper', NaN, [ NaN, NaN ] ), [ 1.0, 2.0, 0.0, 0.0, 3.0, -1.0 ] );
	assertReference( out, zero_skip_upper_nan.x, 'x' );
});

test( 'ztrmv: zero x(j) skips a non-finite column (lower, non-unit)', function t() {
	const out = zeroSkipCase( 'lower', 'non-unit', 3, 1, zeroSkipMatrix( 'lower', Infinity, [ Infinity, 1.0 ] ), [ 3.0, -1.0, 0.0, 0.0, 1.0, 2.0 ] );
	assertReference( out, zero_skip_lower_inf.x, 'x' );
});

test( 'ztrmv: zero x(j) skips a non-finite column (lower, unit, stride 2)', function t() {
	const out = zeroSkipCase( 'lower', 'unit', 3, 2, zeroSkipMatrix( 'lower', NaN, [ NaN, NaN ] ), [ 3.0, -1.0, 0.0, 0.0, 1.0, 2.0 ] );
	assertReference( out, zero_skip_lower_nan.x, 'x' );
});

test( 'ztrmv: zero x(j) leaves signed zeros in x (upper)', function t() {
	const af = new Array( 18 ).fill( 0.0 );
	af.splice( 0, 2, 2.0, 1.0 );
	af.splice( 6, 2, -1.0, 0.5 );
	af.splice( 8, 2, 2.0, 1.0 );
	const out = zeroSkipCase( 'upper', 'non-unit', 2, 1, af, [ -0.0, -0.0, 0.0, 0.0 ] );
	assertReference( out, zero_skip_upper_signed_zeros.x, 'x' );
});

test( 'ztrmv: zero x(j) leaves signed zeros in x (lower)', function t() {
	const af = new Array( 18 ).fill( 0.0 );
	af.splice( 8, 2, 2.0, 1.0 );
	af.splice( 2, 2, -1.0, 0.5 );
	af.splice( 0, 2, 2.0, 1.0 );
	const out = zeroSkipCase( 'lower', 'non-unit', 2, 1, af, [ 0.0, 0.0, -0.0, -0.0 ] );
	assertReference( out, zero_skip_lower_signed_zeros.x, 'x' );
});

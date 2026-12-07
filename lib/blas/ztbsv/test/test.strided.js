/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import ztbsv from './../lib/strided.js';

// FIXTURES //

import upper_notrans_nonunit from './fixtures/upper_notrans_nonunit.json' with { type: 'json' };
import lower_notrans_nonunit from './fixtures/lower_notrans_nonunit.json' with { type: 'json' };
import upper_trans_nonunit from './fixtures/upper_trans_nonunit.json' with { type: 'json' };
import upper_conjtrans_nonunit from './fixtures/upper_conjtrans_nonunit.json' with { type: 'json' };
import lower_trans_nonunit from './fixtures/lower_trans_nonunit.json' with { type: 'json' };
import lower_conjtrans_nonunit from './fixtures/lower_conjtrans_nonunit.json' with { type: 'json' };
import upper_unit from './fixtures/upper_unit.json' with { type: 'json' };
import upper_complex from './fixtures/upper_complex.json' with { type: 'json' };
import upper_k2 from './fixtures/upper_k2.json' with { type: 'json' };
import { assertReference } from '../../../../test/harness/exact.js';
import zero_skip_upper_inf from './fixtures/zero_skip_upper_inf.json' with { type: 'json' };
import zero_skip_upper_nan from './fixtures/zero_skip_upper_nan.json' with { type: 'json' };
import zero_skip_lower_inf from './fixtures/zero_skip_lower_inf.json' with { type: 'json' };
import zero_skip_lower_nan from './fixtures/zero_skip_lower_nan.json' with { type: 'json' };
import zero_skip_upper_signed_zeros from './fixtures/zero_skip_upper_signed_zeros.json' with { type: 'json' };
import zero_skip_lower_signed_zeros from './fixtures/zero_skip_lower_signed_zeros.json' with { type: 'json' };

// FUNCTIONS //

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
		assert.ok(Math.abs( actual[ i ] - expected[ i ] ) <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ]);
	}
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

test( 'ztbsv: main export is a function', function t() {
	assert.strictEqual( typeof ztbsv, 'function' );
});

test( 'ztbsv: upper, no-transpose, non-unit (N=3, K=1)', function t() {

	const tc = upper_notrans_nonunit;
	const AB = new Complex128Array( [ 0, 0, 4, 0, 2, 0, 5, 0, 3, 0, 6, 0 ] );
	const x = new Complex128Array( [ 10, 0, 19, 0, 18, 0 ] );
	ztbsv( 'upper', 'no-transpose', 'non-unit', 3, 1, AB, 1, 2, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-12, 'x' );
});

test( 'ztbsv: lower, no-transpose, non-unit (N=3, K=1)', function t() {

	const tc = lower_notrans_nonunit;
	const AB = new Complex128Array( [ 2, 0, 1, 0, 3, 0, 1, 0, 4, 0, 0, 0 ] );
	const x = new Complex128Array( [ 2, 0, 7, 0, 14, 0 ] );
	ztbsv( 'lower', 'no-transpose', 'non-unit', 3, 1, AB, 1, 2, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-12, 'x' );
});

test( 'ztbsv: upper, transpose, non-unit (N=3, K=1)', function t() {

	const tc = upper_trans_nonunit;
	const AB = new Complex128Array( [ 0, 0, 4, 0, 2, 0, 5, 0, 3, 0, 6, 0 ] );
	const x = new Complex128Array( [ 4, 0, 12, 0, 24, 0 ] );
	ztbsv( 'upper', 'transpose', 'non-unit', 3, 1, AB, 1, 2, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-12, 'x' );
});

test( 'ztbsv: upper, conjugate-transpose, non-unit (N=3, K=1)', function t() {

	const tc = upper_conjtrans_nonunit;
	const AB = new Complex128Array( [ 0, 0, 2, 0, 1, 1, 3, 0, 2, -1, 4, 0 ] );
	const x = new Complex128Array( [ 2, 0, 4, -1, 6, 1 ] );
	ztbsv( 'upper', 'conjugate-transpose', 'non-unit', 3, 1, AB, 1, 2, 0, x, 1, 0 ); // eslint-disable-line max-len
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-12, 'x' );
});

test( 'ztbsv: lower, transpose, non-unit (N=3, K=1)', function t() {

	const tc = lower_trans_nonunit;
	const AB = new Complex128Array( [ 2, 0, 1, 0, 3, 0, 1, 0, 4, 0, 0, 0 ] );
	const x = new Complex128Array( [ 4, 0, 9, 0, 12, 0 ] );
	ztbsv( 'lower', 'transpose', 'non-unit', 3, 1, AB, 1, 2, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-12, 'x' );
});

test( 'ztbsv: lower, conjugate-transpose, non-unit (N=3, K=1)', function t() {

	const tc = lower_conjtrans_nonunit;
	const AB = new Complex128Array( [ 2, 0, 1, 1, 3, 1, 2, -1, 4, 0, 0, 0 ] );
	const x = new Complex128Array( [ 3, -1, 5, 0, 4, 0 ] );
	ztbsv( 'lower', 'conjugate-transpose', 'non-unit', 3, 1, AB, 1, 2, 0, x, 1, 0 ); // eslint-disable-line max-len
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-12, 'x' );
});

test( 'ztbsv: upper, unit diagonal (N=3, K=1)', function t() {

	const tc = upper_unit;
	const AB = new Complex128Array( [ 0, 0, 99, 0, 2, 0, 99, 0, 3, 0, 99, 0 ] );
	const x = new Complex128Array( [ 7, 0, 7, 0, 1, 0 ] );
	ztbsv( 'upper', 'no-transpose', 'unit', 3, 1, AB, 1, 2, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-12, 'x' );
});

test( 'ztbsv: N=0 quick return', function t() {

	const AB = new Complex128Array( 1 );
	const x = new Complex128Array( [ 5, 5 ] );
	const result = ztbsv( 'upper', 'no-transpose', 'non-unit', 0, 1, AB, 1, 1, 0, x, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( result, x );
	const xv = reinterpret( x, 0 );
	assert.strictEqual( xv[ 0 ], 5 );
	assert.strictEqual( xv[ 1 ], 5 );
});

test( 'ztbsv: upper, complex entries (N=3, K=1)', function t() {

	const tc = upper_complex;
	const AB = new Complex128Array( [ 0, 0, 3, 0, 1, 1, 2, 1, 2, -1, 4, -1 ] );
	const x = new Complex128Array( [ 3, 2, 5, 1, 8, -2 ] );
	ztbsv( 'upper', 'no-transpose', 'non-unit', 3, 1, AB, 1, 2, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-12, 'x' );
});

test( 'ztbsv: upper, K=2, N=4', function t() {

	const tc = upper_k2;
	const AB = new Complex128Array([
		0,
		0,
		0,
		0,
		4,
		0,
		0,
		0,
		2,
		0,
		4,
		0,
		1,
		0,
		2,
		0,
		4,
		0,
		1,
		0,
		2,
		0,
		4,
		0
	]);
	const x = new Complex128Array( [ 7, 0, 7, 0, 6, 0, 4, 0 ] );
	ztbsv( 'upper', 'no-transpose', 'non-unit', 4, 2, AB, 1, 3, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-12, 'x' );
});


// Reference zero skips (ticket 0156): the no-transpose branches skip column j when x(j) = (0,0), so a non-finite entry
// in that column (and its diagonal division) never reaches x, and no -0 in x is flipped to +0.

/**
* Runs `ztbsv` with no transpose on the triangle of a 3-by-3 column-major matrix and returns the doubles of `x`.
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
	ztbsv( uplo, 'no-transpose', diag, N, K, new Complex128Array( A.buffer ), 1, 3, 0, x, incx, 0 );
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

test( 'ztbsv: zero x(j) skips a non-finite column (upper, non-unit)', function t() {
	const out = zeroSkipCase( 'upper', 'non-unit', 3, 1, zeroSkipMatrix( 'upper', Infinity, [ 0.0, 0.0 ] ), [ 1.0, 2.0, 0.0, 0.0, 3.0, -1.0 ] );
	assertReference( out, zero_skip_upper_inf.x, 'x' );
});

test( 'ztbsv: zero x(j) skips a non-finite column (upper, unit, stride 2)', function t() {
	const out = zeroSkipCase( 'upper', 'unit', 3, 2, zeroSkipMatrix( 'upper', NaN, [ NaN, NaN ] ), [ 1.0, 2.0, 0.0, 0.0, 3.0, -1.0 ] );
	assertReference( out, zero_skip_upper_nan.x, 'x' );
});

test( 'ztbsv: zero x(j) skips a non-finite column (lower, non-unit)', function t() {
	const out = zeroSkipCase( 'lower', 'non-unit', 3, 1, zeroSkipMatrix( 'lower', Infinity, [ 0.0, 0.0 ] ), [ 3.0, -1.0, 0.0, 0.0, 1.0, 2.0 ] );
	assertReference( out, zero_skip_lower_inf.x, 'x' );
});

test( 'ztbsv: zero x(j) skips a non-finite column (lower, unit, stride 2)', function t() {
	const out = zeroSkipCase( 'lower', 'unit', 3, 2, zeroSkipMatrix( 'lower', NaN, [ NaN, NaN ] ), [ 3.0, -1.0, 0.0, 0.0, 1.0, 2.0 ] );
	assertReference( out, zero_skip_lower_nan.x, 'x' );
});

test( 'ztbsv: zero x(j) leaves signed zeros in x (upper)', function t() {
	const af = new Array( 18 ).fill( 0.0 );
	af.splice( 0, 2, 2.0, 1.0 );
	af.splice( 6, 2, -1.0, 0.5 );
	af.splice( 8, 2, 2.0, 1.0 );
	const out = zeroSkipCase( 'upper', 'non-unit', 2, 1, af, [ -0.0, -0.0, 0.0, 0.0 ] );
	assertReference( out, zero_skip_upper_signed_zeros.x, 'x' );
});

test( 'ztbsv: zero x(j) leaves signed zeros in x (lower)', function t() {
	const af = new Array( 18 ).fill( 0.0 );
	af.splice( 8, 2, 2.0, 1.0 );
	af.splice( 2, 2, -1.0, 0.5 );
	af.splice( 0, 2, 2.0, 1.0 );
	const out = zeroSkipCase( 'lower', 'non-unit', 2, 1, af, [ 0.0, 0.0, -0.0, -0.0 ] );
	assertReference( out, zero_skip_lower_signed_zeros.x, 'x' );
});

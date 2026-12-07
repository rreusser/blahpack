/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import ztpmv from './../../ztpmv/lib/base.js';
import ztpsv from './../lib/strided.js';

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
	assert.strictEqual( actual.length, expected.length, msg + ': length mismatch' ); // eslint-disable-line max-len
	for ( i = 0; i < expected.length; i += 1 ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

// Upper packed AP (4x4) matching Fortran test:
// a11=(5,1), a12=(1,0.5), a22=(6,-1), a13=(0.5,0), a23=(1,-0.5), a33=(7,0.5)
// a14=(0,0), a24=(0.5,1), a34=(1,0), a44=(8,-1)
/**
* UpperAP.
*
* @private
* @returns {*} result
*/
function upperAP( ) {
	return new Complex128Array([
		5,
		1,
		1,
		0.5,
		6,
		-1,
		0.5,
		0,
		1,
		-0.5,
		7,
		0.5,
		0,
		0,
		0.5,
		1,
		1,
		0,
		8,
		-1
	]);
}

// Lower packed AP (4x4) matching Fortran test:
// a11=(5,1), a21=(1,0.5), a31=(0.5,0), a41=(0,0)
// a22=(6,-1), a32=(1,-0.5), a42=(0.5,1)
// a33=(7,0.5), a43=(1,0)
// a44=(8,-1)
/**
* LowerAP.
*
* @private
* @returns {*} result
*/
function lowerAP( ) {
	return new Complex128Array([
		5,
		1,
		1,
		0.5,
		0.5,
		0,
		0,
		0,
		6,
		-1,
		1,
		-0.5,
		0.5,
		1,
		7,
		0.5,
		1,
		0,
		8,
		-1
	]);
}

// Known solution vector: [1+0i, 2+i, 3-i, 4+0.5i]
/**
* KnownX.
*
* @private
* @returns {*} result
*/
function knownX( ) {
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

test( 'ztpsv: base is a function', function t() {
	assert.strictEqual( typeof ztpsv, 'function' );
});

test( 'ztpsv: upper, no-transpose, non-unit (N=4)', function t() {

	const tc = upper_no_trans_nonunit;
	const ap = upperAP();
	const x = knownX();
	ztpmv( 'upper', 'no-transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 );
	const result = ztpsv( 'upper', 'no-transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 );
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 1e-14, 'x' );
});

test( 'ztpsv: upper, transpose, non-unit (N=4)', function t() {
	const tc = upper_trans_nonunit;
	const ap = upperAP();
	const x = knownX();
	ztpmv( 'upper', 'transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 );
	ztpsv( 'upper', 'transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 1e-14, 'x' );
});

test( 'ztpsv: upper, conjugate-transpose, non-unit (N=4)', function t() {
	const tc = upper_conj_trans_nonunit;
	const ap = upperAP();
	const x = knownX();
	ztpmv( 'upper', 'conjugate-transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 );
	ztpsv( 'upper', 'conjugate-transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 1e-14, 'x' );
});

test( 'ztpsv: upper, no-transpose, unit diagonal (N=4)', function t() {
	const tc = upper_no_trans_unit;
	const ap = upperAP();
	const x = knownX();
	ztpmv( 'upper', 'no-transpose', 'unit', 4, ap, 1, 0, x, 1, 0 );
	ztpsv( 'upper', 'no-transpose', 'unit', 4, ap, 1, 0, x, 1, 0 );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 1e-14, 'x' );
});

test( 'ztpsv: lower, no-transpose, non-unit (N=4)', function t() {
	const tc = lower_no_trans_nonunit;
	const ap = lowerAP();
	const x = knownX();
	ztpmv( 'lower', 'no-transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 );
	ztpsv( 'lower', 'no-transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 1e-14, 'x' );
});

test( 'ztpsv: lower, transpose, non-unit (N=4)', function t() {
	const tc = lower_trans_nonunit;
	const ap = lowerAP();
	const x = knownX();
	ztpmv( 'lower', 'transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 );
	ztpsv( 'lower', 'transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 1e-14, 'x' );
});

test( 'ztpsv: lower, conjugate-transpose, non-unit (N=4)', function t() {
	const tc = lower_conj_trans_nonunit;
	const ap = lowerAP();
	const x = knownX();
	ztpmv( 'lower', 'conjugate-transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 );
	ztpsv( 'lower', 'conjugate-transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 1e-14, 'x' );
});

test( 'ztpsv: lower, no-transpose, unit diagonal (N=4)', function t() {
	const tc = lower_no_trans_unit;
	const ap = lowerAP();
	const x = knownX();
	ztpmv( 'lower', 'no-transpose', 'unit', 4, ap, 1, 0, x, 1, 0 );
	ztpsv( 'lower', 'no-transpose', 'unit', 4, ap, 1, 0, x, 1, 0 );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 1e-14, 'x' );
});

test( 'ztpsv: N=0 quick return', function t() {

	const tc = n_zero;
	const ap = upperAP();
	const x = new Complex128Array( [ 99, 0 ] );
	const result = ztpsv( 'upper', 'no-transpose', 'non-unit', 0, ap, 1, 0, x, 1, 0 );
	assert.strictEqual( result, x );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 1e-14, 'x' );
});

test( 'ztpsv: upper, no-transpose, non-unit, strideX=2 (N=4)', function t() {
	const tc = upper_stride_2;
	const ap = upperAP();

	// x with stride 2: [(1,0), (0,0), (2,1), (0,0), (3,-1), (0,0), (4,0.5), (0,0)]
	const x = new Complex128Array( [ 1, 0, 0, 0, 2, 1, 0, 0, 3, -1, 0, 0, 4, 0.5, 0, 0 ] ); // eslint-disable-line max-len
	ztpmv( 'upper', 'no-transpose', 'non-unit', 4, ap, 1, 0, x, 2, 0 );
	ztpsv( 'upper', 'no-transpose', 'non-unit', 4, ap, 1, 0, x, 2, 0 );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 1e-14, 'x' );
});

test( 'ztpsv: N=1, scalar case', function t() {
	const tc = scalar;
	const ap = new Complex128Array( [ 5, 2 ] );
	const x = new Complex128Array( [ 3, -1 ] );

	// For N=1: ztpsv just divides x[0] by A[0,0] = (5+2i)

	// x[0] = (3-i) / (5+2i)
	ztpsv( 'upper', 'no-transpose', 'non-unit', 1, ap, 1, 0, x, 1, 0 );
	assertArrayClose( toArray( reinterpret( x, 0 ) ), tc.x, 1e-14, 'x' );
});

test( 'ztpsv: upper, transpose, unit diagonal (N=4)', function t() {

	const ap = upperAP();
	const x = knownX();
	ztpmv( 'upper', 'transpose', 'unit', 4, ap, 1, 0, x, 1, 0 );
	ztpsv( 'upper', 'transpose', 'unit', 4, ap, 1, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertClose( xv[ 0 ], 1.0, 1e-14, 'x[0]' );
	assertClose( xv[ 1 ], 0.0, 1e-14, 'x[1]' );
	assertClose( xv[ 2 ], 2.0, 1e-14, 'x[2]' );
	assertClose( xv[ 3 ], 1.0, 1e-14, 'x[3]' );
});

test( 'ztpsv: lower, transpose, unit diagonal (N=4)', function t() {

	const ap = lowerAP();
	const x = knownX();
	ztpmv( 'lower', 'transpose', 'unit', 4, ap, 1, 0, x, 1, 0 );
	ztpsv( 'lower', 'transpose', 'unit', 4, ap, 1, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertClose( xv[ 0 ], 1.0, 1e-14, 'x[0]' );
	assertClose( xv[ 1 ], 0.0, 1e-14, 'x[1]' );
	assertClose( xv[ 6 ], 4.0, 1e-14, 'x[6]' );
	assertClose( xv[ 7 ], 0.5, 1e-14, 'x[7]' );
});

test( 'ztpsv: upper, conjugate-transpose, unit diagonal (N=4)', function t() {

	const ap = upperAP();
	const x = knownX();
	ztpmv( 'upper', 'conjugate-transpose', 'unit', 4, ap, 1, 0, x, 1, 0 );
	ztpsv( 'upper', 'conjugate-transpose', 'unit', 4, ap, 1, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertClose( xv[ 0 ], 1.0, 1e-14, 'x[0]' );
	assertClose( xv[ 1 ], 0.0, 1e-14, 'x[1]' );
	assertClose( xv[ 4 ], 3.0, 1e-14, 'x[4]' );
	assertClose( xv[ 5 ], -1.0, 1e-14, 'x[5]' );
});

test( 'ztpsv: lower, conjugate-transpose, unit diagonal (N=4)', function t() {

	const ap = lowerAP();
	const x = knownX();
	ztpmv( 'lower', 'conjugate-transpose', 'unit', 4, ap, 1, 0, x, 1, 0 );
	ztpsv( 'lower', 'conjugate-transpose', 'unit', 4, ap, 1, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	assertClose( xv[ 0 ], 1.0, 1e-14, 'x[0]' );
	assertClose( xv[ 1 ], 0.0, 1e-14, 'x[1]' );
	assertClose( xv[ 6 ], 4.0, 1e-14, 'x[6]' );
	assertClose( xv[ 7 ], 0.5, 1e-14, 'x[7]' );
});

test( 'ztpsv: x with all zeros remains zeros (upper, no-transpose)', function t() { // eslint-disable-line max-len
	let i;

	const ap = upperAP();
	const x = new Complex128Array( [ 0, 0, 0, 0, 0, 0, 0, 0 ] );
	ztpsv( 'upper', 'no-transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	for ( i = 0; i < 8; i += 1 ) {
		assert.strictEqual( xv[ i ], 0.0, 'x[' + i + '] should be zero' );
	}
});

test( 'ztpsv: x with all zeros remains zeros (lower, no-transpose)', function t() { // eslint-disable-line max-len
	let i;

	const ap = lowerAP();
	const x = new Complex128Array( [ 0, 0, 0, 0, 0, 0, 0, 0 ] );
	ztpsv( 'lower', 'no-transpose', 'non-unit', 4, ap, 1, 0, x, 1, 0 );
	const xv = reinterpret( x, 0 );
	for ( i = 0; i < 8; i += 1 ) {
		assert.strictEqual( xv[ i ], 0.0, 'x[' + i + '] should be zero' );
	}
});

test( 'ztpsv: lower, no-transpose, stride 2 (N=4)', function t() {

	const ap = lowerAP();
	const x = new Complex128Array( [ 1, 0, 0, 0, 2, 1, 0, 0, 3, -1, 0, 0, 4, 0.5, 0, 0 ] ); // eslint-disable-line max-len
	ztpmv( 'lower', 'no-transpose', 'non-unit', 4, ap, 1, 0, x, 2, 0 );
	ztpsv( 'lower', 'no-transpose', 'non-unit', 4, ap, 1, 0, x, 2, 0 );
	const xv = reinterpret( x, 0 );
	assertClose( xv[ 0 ], 1.0, 1e-14, 'x[0]' );
	assertClose( xv[ 1 ], 0.0, 1e-14, 'x[1]' );
	assertClose( xv[ 4 ], 2.0, 1e-14, 'x[4]' );
	assertClose( xv[ 5 ], 1.0, 1e-14, 'x[5]' );
});

test( 'ztpsv: with non-zero offsetAP and offsetX', function t() {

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
	const result = ztpsv( 'upper', 'no-transpose', 'non-unit', 1, ap, 1, 2, x, 1, 1 );
	assert.strictEqual( result, x );
	const xv = reinterpret( x, 0 );
	assertClose( xv[ 2 ], 13.0 / 29.0, 1e-14, 'x real' );
	assertClose( xv[ 3 ], -11.0 / 29.0, 1e-14, 'x imag' );
});

test( 'ztpsv: upper, transpose, stride 2 (N=4)', function t() {

	const ap = upperAP();
	const x = new Complex128Array( [ 1, 0, 0, 0, 2, 1, 0, 0, 3, -1, 0, 0, 4, 0.5, 0, 0 ] ); // eslint-disable-line max-len
	ztpmv( 'upper', 'transpose', 'non-unit', 4, ap, 1, 0, x, 2, 0 );
	ztpsv( 'upper', 'transpose', 'non-unit', 4, ap, 1, 0, x, 2, 0 );
	const xv = reinterpret( x, 0 );
	assertClose( xv[ 0 ], 1.0, 1e-14, 'x[0]' );
	assertClose( xv[ 1 ], 0.0, 1e-14, 'x[1]' );
});

test( 'ztpsv: lower, conjugate-transpose, stride 2 (N=4)', function t() {

	const ap = lowerAP();
	const x = new Complex128Array( [ 1, 0, 0, 0, 2, 1, 0, 0, 3, -1, 0, 0, 4, 0.5, 0, 0 ] ); // eslint-disable-line max-len
	ztpmv( 'lower', 'conjugate-transpose', 'non-unit', 4, ap, 1, 0, x, 2, 0 );
	ztpsv( 'lower', 'conjugate-transpose', 'non-unit', 4, ap, 1, 0, x, 2, 0 );
	const xv = reinterpret( x, 0 );
	assertClose( xv[ 0 ], 1.0, 1e-14, 'x[0]' );
	assertClose( xv[ 1 ], 0.0, 1e-14, 'x[1]' );
});


// Reference zero skips (ticket 0156): the no-transpose branches skip column j when x(j) = (0,0), so a non-finite entry
// in that column (and its diagonal division) never reaches x, and no -0 in x is flipped to +0.

/**
* Runs `ztpsv` with no transpose on the triangle of a 3-by-3 column-major matrix and returns the doubles of `x`.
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
	ztpsv( uplo, 'no-transpose', diag, N, new Complex128Array( A.buffer ), 1, 0, x, incx, 0 );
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

test( 'ztpsv: zero x(j) skips a non-finite column (upper, non-unit)', function t() {
	const out = zeroSkipCase( 'upper', 'non-unit', 3, 1, zeroSkipMatrix( 'upper', Infinity, [ 0.0, 0.0 ] ), [ 1.0, 2.0, 0.0, 0.0, 3.0, -1.0 ] );
	assertReference( out, zero_skip_upper_inf.x, 'x' );
});

test( 'ztpsv: zero x(j) skips a non-finite column (upper, unit, stride 2)', function t() {
	const out = zeroSkipCase( 'upper', 'unit', 3, 2, zeroSkipMatrix( 'upper', NaN, [ NaN, NaN ] ), [ 1.0, 2.0, 0.0, 0.0, 3.0, -1.0 ] );
	assertReference( out, zero_skip_upper_nan.x, 'x' );
});

test( 'ztpsv: zero x(j) skips a non-finite column (lower, non-unit)', function t() {
	const out = zeroSkipCase( 'lower', 'non-unit', 3, 1, zeroSkipMatrix( 'lower', Infinity, [ 0.0, 0.0 ] ), [ 3.0, -1.0, 0.0, 0.0, 1.0, 2.0 ] );
	assertReference( out, zero_skip_lower_inf.x, 'x' );
});

test( 'ztpsv: zero x(j) skips a non-finite column (lower, unit, stride 2)', function t() {
	const out = zeroSkipCase( 'lower', 'unit', 3, 2, zeroSkipMatrix( 'lower', NaN, [ NaN, NaN ] ), [ 3.0, -1.0, 0.0, 0.0, 1.0, 2.0 ] );
	assertReference( out, zero_skip_lower_nan.x, 'x' );
});

test( 'ztpsv: zero x(j) leaves signed zeros in x (upper)', function t() {
	const af = new Array( 18 ).fill( 0.0 );
	af.splice( 0, 2, 2.0, 1.0 );
	af.splice( 6, 2, -1.0, 0.5 );
	af.splice( 8, 2, 2.0, 1.0 );
	const out = zeroSkipCase( 'upper', 'non-unit', 2, 1, af, [ -0.0, -0.0, 0.0, 0.0 ] );
	assertReference( out, zero_skip_upper_signed_zeros.x, 'x' );
});

test( 'ztpsv: zero x(j) leaves signed zeros in x (lower)', function t() {
	const af = new Array( 18 ).fill( 0.0 );
	af.splice( 8, 2, 2.0, 1.0 );
	af.splice( 2, 2, -1.0, 0.5 );
	af.splice( 0, 2, 2.0, 1.0 );
	const out = zeroSkipCase( 'lower', 'non-unit', 2, 1, af, [ 0.0, 0.0, -0.0, -0.0 ] );
	assertReference( out, zero_skip_lower_signed_zeros.x, 'x' );
});

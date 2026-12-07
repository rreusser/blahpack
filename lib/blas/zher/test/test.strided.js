/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import { assertReference, EXACT_ONLY } from '../../../../test/harness/exact.js';
import zher from './../lib/strided.js';
const strided = zher;

// FIXTURES //

import upper_basic from './fixtures/upper_basic.json' with { type: 'json' };
import lower_basic from './fixtures/lower_basic.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import upper_stride from './fixtures/upper_stride.json' with { type: 'json' };
import lower_stride from './fixtures/lower_stride.json' with { type: 'json' };
import upper_alpha2 from './fixtures/upper_alpha2.json' with { type: 'json' };
import upper_zeros from './fixtures/upper_zeros.json' with { type: 'json' };
import lower_zeros from './fixtures/lower_zeros.json' with { type: 'json' };
import negative_stride from './fixtures/negative_stride.json' with { type: 'json' };
import signedZerosLower from './fixtures/signed_zeros_lower.json' with { type: 'json' };
import signedZerosUpper from './fixtures/signed_zeros_upper.json' with { type: 'json' };
import zeroSkipUpperInf from './fixtures/zero_skip_upper_inf.json' with { type: 'json' };
import zeroSkipUpperNan from './fixtures/zero_skip_upper_nan.json' with { type: 'json' };
import zeroSkipUpperSignedZero from './fixtures/zero_skip_upper_signed_zero.json' with { type: 'json' };
import zeroSkipLowerInf from './fixtures/zero_skip_lower_inf.json' with { type: 'json' };
import zeroSkipLowerNan from './fixtures/zero_skip_lower_nan.json' with { type: 'json' };
import zeroSkipLowerSignedZero from './fixtures/zero_skip_lower_signed_zero.json' with { type: 'json' };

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

test( 'zher: upper_basic (UPLO=U, N=2, alpha=1)', function t() {

	const tc = upper_basic;
	const A = new Complex128Array([
		2,
		0,
		0,
		0,
		1,
		1,
		3,
		0
	]);
	const x = new Complex128Array( [ 1, 0, 0, 1 ] );
	const result = zher( 'upper', 2, 1.0, x, 1, 0, A, 1, 2, 0 );
	assert.strictEqual( result, A );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zher: lower_basic (UPLO=L, N=2, alpha=1)', function t() {

	const tc = lower_basic;
	const A = new Complex128Array([
		2,
		0,
		1,
		-1,
		0,
		0,
		3,
		0
	]);
	const x = new Complex128Array( [ 1, 0, 0, 1 ] );
	const result = zher( 'lower', 2, 1.0, x, 1, 0, A, 1, 2, 0 );
	assert.strictEqual( result, A );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zher: n_zero (N=0 quick return)', function t() {

	const tc = n_zero;
	const A = new Complex128Array( [ 99, 88 ] );
	const x = new Complex128Array( 0 );
	const result = zher( 'upper', 0, 1.0, x, 1, 0, A, 1, 1, 0 );
	assert.strictEqual( result, A );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zher: alpha_zero (alpha=0 quick return)', function t() {

	const tc = alpha_zero;
	const A = new Complex128Array( [ 99, 88 ] );
	const x = new Complex128Array( [ 1, 2 ] );
	const result = zher( 'upper', 1, 0.0, x, 1, 0, A, 1, 1, 0 );
	assert.strictEqual( result, A );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zher: n_one (N=1)', function t() {

	const tc = n_one;
	const A = new Complex128Array( [ 5, 0 ] );
	const x = new Complex128Array( [ 2, 3 ] );
	const result = zher( 'upper', 1, 1.0, x, 1, 0, A, 1, 1, 0 );
	assert.strictEqual( result, A, 'returns A' );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zher: upper_stride (UPLO=U, N=3, incx=2, alpha=2)', function t() {

	const tc = upper_stride;
	const A = new Complex128Array([
		2,
		0,
		0,
		0,
		0,
		0,
		1,
		1,
		3,
		0,
		0,
		0,
		2,
		-1,
		1,
		2,
		4,
		0
	]);
	const x = new Complex128Array( [ 1, 0, 0, 0, 0, 1, 0, 0, 1, 1 ] );
	const result = zher( 'upper', 3, 2.0, x, 2, 0, A, 1, 3, 0 );
	assert.strictEqual( result, A );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zher: lower_stride (UPLO=L, N=3, incx=2, alpha=2)', function t() {

	const tc = lower_stride;
	const A = new Complex128Array([
		2,
		0,
		1,
		-1,
		2,
		1,
		0,
		0,
		3,
		0,
		1,
		-2,
		0,
		0,
		0,
		0,
		4,
		0
	]);
	const x = new Complex128Array( [ 1, 0, 0, 0, 0, 1, 0, 0, 1, 1 ] );
	const result = zher( 'lower', 3, 2.0, x, 2, 0, A, 1, 3, 0 );
	assert.strictEqual( result, A );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zher: upper_alpha2 (UPLO=U, N=3, alpha=2)', function t() {

	const tc = upper_alpha2;
	const A = new Complex128Array([
		1,
		0,
		0,
		0,
		0,
		0,
		2,
		1,
		3,
		0,
		0,
		0,
		0,
		-1,
		1,
		1,
		5,
		0
	]);
	const x = new Complex128Array( [ 1, 1, 2, 0, 0, 3 ] );
	const result = zher( 'upper', 3, 2.0, x, 1, 0, A, 1, 3, 0 );
	assert.strictEqual( result, A );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zher: upper_zeros (x has zeros, tests skip branch)', function t() {

	const tc = upper_zeros;
	const A = new Complex128Array([
		1,
		0.5,
		0,
		0,
		2,
		1,
		3,
		0.7
	]);
	const x = new Complex128Array( [ 0, 0, 1, 0 ] );
	const result = zher( 'upper', 2, 1.0, x, 1, 0, A, 1, 2, 0 );
	assert.strictEqual( result, A );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zher: lower_zeros (x has zeros, tests skip branch)', function t() {

	const tc = lower_zeros;
	const A = new Complex128Array([
		1,
		0.5,
		2,
		-1,
		0,
		0,
		3,
		0.7
	]);
	const x = new Complex128Array( [ 0, 0, 1, 0 ] );
	const result = zher( 'lower', 2, 1.0, x, 1, 0, A, 1, 2, 0 );
	assert.strictEqual( result, A );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zher: negative_stride (UPLO=U, N=2, incx=-1)', function t() {

	const tc = negative_stride;
	const A = new Complex128Array([
		2,
		0,
		0,
		0,
		1,
		1,
		3,
		0
	]);
	const x = new Complex128Array( [ 0, 1, 1, 0 ] );
	const result = zher( 'upper', 2, 1.0, x, -1, 1, A, 1, 2, 0 );
	assert.strictEqual( result, A );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

// strided validation tests

test( 'zher: strided throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		strided( 'invalid', 2, 1.0, new Complex128Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'zher: strided throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		strided( 'upper', -1, 1.0, new Complex128Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'zher: strided throws RangeError for zero strideX', function t() {
	assert.throws( function throws() {
		strided( 'upper', 2, 1.0, new Complex128Array( 2 ), 0, 0, new Complex128Array( 4 ), 1, 2, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'zher: signed zeros at the mixed real/complex sites (lower), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	const x = new Complex128Array( [ 1, 0, -0, 1 ] );
	const A = new Complex128Array( [ 0.5, 0.5, -0, 0.5, 0.5, 2, 0, -1 ] );
	zher( 'lower', 2, 0.5, x, 1, 0, A, 1, 2, 0 );
	assertReference( reinterpret( A, 0 ), signedZerosLower.A, 'A' );
});

test( 'zher: signed zeros at the mixed real/complex sites (upper), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	const x = new Complex128Array( [ 0, -0, -0, 0.5 ] );
	const A = new Complex128Array( [ 0, -0, 1, -1, -0, 0, 0.5, 0 ] );
	zher( 'upper', 2, 0.5, x, 1, 0, A, 1, 2, 0 );
	assertReference( reinterpret( A, 0 ), signedZerosUpper.A, 'A' );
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
* Returns the inputs of a zero-skip case (as in `test/fortran/test_zher.f90`, `zs_zher`).
*
* @private
* @param {string} kind - `inf`, `nan` or `signed_zero`
* @returns {Object} `A` (interleaved doubles), `x`, `y`
*/
function zeroSkipInputs( kind ) {
	const Av = new Float64Array( 72 );
	const x = new Float64Array( [ 1, 1, 0, 0, 3, -1, 0, 1, 0, 0, 6, 0.5 ] );
	const y = new Float64Array( [ 2, 0, 0, 0, -1, 1, 1, 0, 0, 0, 5, -1 ] );
	let k;
	for ( k = 0; k < 36; k++ ) {
		Av[ 2 * k ] = 0.5 * ( k + 1 );
		Av[ ( 2 * k ) + 1 ] = 0.25 * ( k + 1 );
	}
	if ( kind === 'inf' ) {
		x[ 4 ] = Infinity;
	} else if ( kind === 'nan' ) {
		x[ 4 ] = NaN;
	} else {
		Av.fill( -0.0 );
		x[ 8 ] = -0.0;
		y[ 3 ] = -0.0;
	}
	return { 'A': Av, 'x': new Complex128Array( x ), 'y': new Complex128Array( y ) };
}

test( 'zher: a zero x(j) skips column j as in the reference (upper): inf (ticket 0156)', { 'skip': EXACT_ONLY }, function t() { // alpha*conj(Inf) is (Inf, NaN) in gfortran, (Inf, -0) componentwise (ticket 0152)
	let A;
	let v;
	v = zeroSkipInputs( 'inf' );
	A = new Complex128Array( v.A );
	zher( 'upper', 6, 2.0, v.x, 1, 0, A, 1, 6, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipUpperInf.A, 'column-major' );
	v = zeroSkipInputs( 'inf' );
	A = new Complex128Array( zeroSkipTranspose( v.A, 2 ) );
	zher( 'upper', 6, 2.0, v.x, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( reinterpret( A, 0 ), 2 ), zeroSkipUpperInf.A, 'row-major' );
});

test( 'zher: a zero x(j) skips column j as in the reference (upper): nan (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'nan' );
	A = new Complex128Array( v.A );
	zher( 'upper', 6, 2.0, v.x, 1, 0, A, 1, 6, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipUpperNan.A, 'column-major' );
	v = zeroSkipInputs( 'nan' );
	A = new Complex128Array( zeroSkipTranspose( v.A, 2 ) );
	zher( 'upper', 6, 2.0, v.x, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( reinterpret( A, 0 ), 2 ), zeroSkipUpperNan.A, 'row-major' );
});

test( 'zher: a zero x(j) skips column j as in the reference (upper): signed_zero (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'signed_zero' );
	A = new Complex128Array( v.A );
	zher( 'upper', 6, 2.0, v.x, 1, 0, A, 1, 6, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipUpperSignedZero.A, 'column-major' );
	v = zeroSkipInputs( 'signed_zero' );
	A = new Complex128Array( zeroSkipTranspose( v.A, 2 ) );
	zher( 'upper', 6, 2.0, v.x, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( reinterpret( A, 0 ), 2 ), zeroSkipUpperSignedZero.A, 'row-major' );
});

test( 'zher: a zero x(j) skips column j as in the reference (lower): inf (ticket 0156)', { 'skip': EXACT_ONLY }, function t() { // alpha*conj(Inf) is (Inf, NaN) in gfortran, (Inf, -0) componentwise (ticket 0152)
	let A;
	let v;
	v = zeroSkipInputs( 'inf' );
	A = new Complex128Array( v.A );
	zher( 'lower', 6, 2.0, v.x, 1, 0, A, 1, 6, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipLowerInf.A, 'column-major' );
	v = zeroSkipInputs( 'inf' );
	A = new Complex128Array( zeroSkipTranspose( v.A, 2 ) );
	zher( 'lower', 6, 2.0, v.x, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( reinterpret( A, 0 ), 2 ), zeroSkipLowerInf.A, 'row-major' );
});

test( 'zher: a zero x(j) skips column j as in the reference (lower): nan (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'nan' );
	A = new Complex128Array( v.A );
	zher( 'lower', 6, 2.0, v.x, 1, 0, A, 1, 6, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipLowerNan.A, 'column-major' );
	v = zeroSkipInputs( 'nan' );
	A = new Complex128Array( zeroSkipTranspose( v.A, 2 ) );
	zher( 'lower', 6, 2.0, v.x, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( reinterpret( A, 0 ), 2 ), zeroSkipLowerNan.A, 'row-major' );
});

test( 'zher: a zero x(j) skips column j as in the reference (lower): signed_zero (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'signed_zero' );
	A = new Complex128Array( v.A );
	zher( 'lower', 6, 2.0, v.x, 1, 0, A, 1, 6, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipLowerSignedZero.A, 'column-major' );
	v = zeroSkipInputs( 'signed_zero' );
	A = new Complex128Array( zeroSkipTranspose( v.A, 2 ) );
	zher( 'lower', 6, 2.0, v.x, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( reinterpret( A, 0 ), 2 ), zeroSkipLowerSignedZero.A, 'row-major' );
});

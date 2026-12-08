/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import { EXACT, assertReference, toHex } from '../../../../test/harness/exact.js';
import zherk from './../lib/strided.js';
const strided = zherk;

// FIXTURES //

import upper_n from './fixtures/upper_n.json' with { type: 'json' };
import lower_n from './fixtures/lower_n.json' with { type: 'json' };
import upper_c from './fixtures/upper_c.json' with { type: 'json' };
import lower_c from './fixtures/lower_c.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import alpha_zero_beta_zero from './fixtures/alpha_zero_beta_zero.json' with { type: 'json' };
import alpha_zero_beta_zero_lower from './fixtures/alpha_zero_beta_zero_lower.json' with { type: 'json' };
import alpha_zero_beta_scale_lower from './fixtures/alpha_zero_beta_scale_lower.json' with { type: 'json' };
import beta_zero from './fixtures/beta_zero.json' with { type: 'json' };
import upper_n_beta_half from './fixtures/upper_n_beta_half.json' with { type: 'json' };
import lower_n_beta_zero from './fixtures/lower_n_beta_zero.json' with { type: 'json' };
import lower_n_beta_half from './fixtures/lower_n_beta_half.json' with { type: 'json' };
import upper_c_beta_zero from './fixtures/upper_c_beta_zero.json' with { type: 'json' };
import lower_c_beta_zero from './fixtures/lower_c_beta_zero.json' with { type: 'json' };
import signedZerosUpperC from './fixtures/signed_zeros_upper_c.json' with { type: 'json' };
import signedZerosLowerC from './fixtures/signed_zeros_lower_c.json' with { type: 'json' };
import signedZerosLowerN from './fixtures/signed_zeros_lower_n.json' with { type: 'json' };
import signedZerosUpperN from './fixtures/signed_zeros_upper_n.json' with { type: 'json' };
import skip_upper_inf from './fixtures/skip_upper_inf.json' with { type: 'json' };
import skip_upper_nan from './fixtures/skip_upper_nan.json' with { type: 'json' };
import skip_lower_inf from './fixtures/skip_lower_inf.json' with { type: 'json' };
import skip_lower_nan from './fixtures/skip_lower_nan.json' with { type: 'json' };
import skip_alpha_inf from './fixtures/skip_alpha_inf.json' with { type: 'json' };
import skip_alpha_inf_lower from './fixtures/skip_alpha_inf_lower.json' with { type: 'json' };
import skip_tiled_upper_inf from './fixtures/skip_tiled_upper_inf.json' with { type: 'json' };
import skip_tiled_lower_inf from './fixtures/skip_tiled_lower_inf.json' with { type: 'json' };
import skip_tiled_lower_nan from './fixtures/skip_tiled_lower_nan.json' with { type: 'json' };
import k_zero_un from './fixtures/k_zero_un.json' with { type: 'json' };
import k_zero_ln from './fixtures/k_zero_ln.json' with { type: 'json' };
import k_zero_uc from './fixtures/k_zero_uc.json' with { type: 'json' };
import k_zero_lc from './fixtures/k_zero_lc.json' with { type: 'json' };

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

test( 'zherk: upper_N', function t() {
	const tc = upper_n;

	// A is 3x2 complex, C is 3x3 complex
	const A = new Complex128Array( [ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 ] );
	const C = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0 ] ); // eslint-disable-line max-len
	zherk( 'upper', 'no-transpose', 3, 2, 2.0, A, 1, 3, 0, 1.0, C, 1, 3, 0 );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zherk: lower_N', function t() {
	const tc = lower_n;
	const A = new Complex128Array( [ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 ] );
	const C = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0 ] ); // eslint-disable-line max-len
	zherk( 'lower', 'no-transpose', 3, 2, 2.0, A, 1, 3, 0, 1.0, C, 1, 3, 0 );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zherk: upper_C', function t() {
	const tc = upper_c;

	// A is 2x3 complex
	const A = new Complex128Array( [ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 ] );
	const C = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0 ] ); // eslint-disable-line max-len
	zherk( 'upper', 'conjugate-transpose', 3, 2, 2.0, A, 1, 2, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zherk: lower_C', function t() {
	const tc = lower_c;
	const A = new Complex128Array( [ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 ] );
	const C = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0 ] ); // eslint-disable-line max-len
	zherk( 'lower', 'conjugate-transpose', 3, 2, 2.0, A, 1, 2, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zherk: alpha_zero', function t() {
	const tc = alpha_zero;
	const A = new Complex128Array( 6 );
	const C = new Complex128Array( [ 2, 0, 0, 0, 0, 0, 3, 1, 4, 0, 0, 0, 5, 2, 6, 3, 7, 0 ] ); // eslint-disable-line max-len
	zherk( 'upper', 'no-transpose', 3, 2, 0.0, A, 1, 3, 0, 2.0, C, 1, 3, 0 );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zherk: alpha_zero_beta_zero', function t() {
	const tc = alpha_zero_beta_zero;
	const A = new Complex128Array( 6 );
	const C = new Complex128Array( [ 5, 0, 0, 0, 0, 0, 6, 1, 7, 0, 0, 0, 8, 2, 9, 3, 10, 0 ] ); // eslint-disable-line max-len
	zherk( 'upper', 'no-transpose', 3, 2, 0.0, A, 1, 3, 0, 0.0, C, 1, 3, 0 );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zherk: alpha_zero_beta_zero_lower', function t() {
	const tc = alpha_zero_beta_zero_lower;
	const A = new Complex128Array( 6 );
	const C = new Complex128Array( [ 5, 0, 6, 1, 7, 2, 0, 0, 8, 0, 9, 3, 0, 0, 0, 0, 10, 0 ] ); // eslint-disable-line max-len
	zherk( 'lower', 'no-transpose', 3, 2, 0.0, A, 1, 3, 0, 0.0, C, 1, 3, 0 );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zherk: alpha_zero_beta_scale_lower', function t() {
	const tc = alpha_zero_beta_scale_lower;
	const A = new Complex128Array( 6 );
	const C = new Complex128Array( [ 2, 0, 3, 1, 5, 2, 0, 0, 4, 0, 6, 3, 0, 0, 0, 0, 7, 0 ] ); // eslint-disable-line max-len
	zherk( 'lower', 'no-transpose', 3, 2, 0.0, A, 1, 3, 0, 3.0, C, 1, 3, 0 );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zherk: beta_zero', function t() {
	const tc = beta_zero;
	const A = new Complex128Array( [ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 ] );
	const C = new Complex128Array( [ 99, 0, 0, 0, 0, 0, 0, 0, 99, 0, 0, 0, 0, 0, 0, 0, 99, 0 ] ); // eslint-disable-line max-len
	zherk( 'upper', 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, 0.0, C, 1, 3, 0 );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zherk: upper_N_beta_half', function t() {
	const tc = upper_n_beta_half;
	const A = new Complex128Array( [ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 ] );
	const C = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0 ] ); // eslint-disable-line max-len
	zherk( 'upper', 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, 0.5, C, 1, 3, 0 );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zherk: lower_N_beta_zero', function t() {
	const tc = lower_n_beta_zero;
	const A = new Complex128Array( [ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 ] );
	const C = new Complex128Array( [ 99, 0, 0, 0, 0, 0, 0, 0, 99, 0, 0, 0, 0, 0, 0, 0, 99, 0 ] ); // eslint-disable-line max-len
	zherk( 'lower', 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, 0.0, C, 1, 3, 0 );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zherk: lower_N_beta_half', function t() {
	const tc = lower_n_beta_half;
	const A = new Complex128Array( [ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 ] );
	const C = new Complex128Array( [ 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0 ] ); // eslint-disable-line max-len
	zherk( 'lower', 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, 0.5, C, 1, 3, 0 );
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zherk: upper_C_beta_zero', function t() {
	const tc = upper_c_beta_zero;
	const A = new Complex128Array( [ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 ] );
	const C = new Complex128Array( [ 99, 0, 0, 0, 0, 0, 0, 0, 99, 0, 0, 0, 0, 0, 0, 0, 99, 0 ] ); // eslint-disable-line max-len
	zherk( 'upper', 'conjugate-transpose', 3, 2, 1.0, A, 1, 2, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zherk: lower_C_beta_zero', function t() {
	const tc = lower_c_beta_zero;
	const A = new Complex128Array( [ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 ] );
	const C = new Complex128Array( [ 99, 0, 0, 0, 0, 0, 0, 0, 99, 0, 0, 0, 0, 0, 0, 0, 99, 0 ] ); // eslint-disable-line max-len
	zherk( 'lower', 'conjugate-transpose', 3, 2, 1.0, A, 1, 2, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zherk: n_zero quick return', function t() {

	const A = new Complex128Array( 1 );
	const C = new Complex128Array( 1 );
	const result = zherk( 'upper', 'no-transpose', 0, 2, 1.0, A, 1, 1, 0, 1.0, C, 1, 1, 0 ); // eslint-disable-line max-len
	assert.ok( result === C );
});

// NDARRAY VALIDATION TESTS //

test( 'strided: throws TypeError for invalid uplo', function t() {
	const A = new Complex128Array( 6 );
	const C = new Complex128Array( 9 );
	assert.throws( function f() {
		strided( 'invalid', 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, 1.0, C, 1, 3, 0 );
	}, TypeError );
});

test( 'strided: throws TypeError for invalid trans', function t() {
	const A = new Complex128Array( 6 );
	const C = new Complex128Array( 9 );
	assert.throws( function f() {
		strided( 'upper', 'invalid', 3, 2, 1.0, A, 1, 3, 0, 1.0, C, 1, 3, 0 );
	}, TypeError );
});

test( 'strided: throws RangeError for negative N', function t() {
	const A = new Complex128Array( 6 );
	const C = new Complex128Array( 9 );
	assert.throws( function f() {
		strided( 'upper', 'no-transpose', -1, 2, 1.0, A, 1, 3, 0, 1.0, C, 1, 3, 0 );
	}, RangeError );
});

test( 'strided: throws RangeError for negative K', function t() {
	const A = new Complex128Array( 6 );
	const C = new Complex128Array( 9 );
	assert.throws( function f() {
		strided( 'upper', 'no-transpose', 3, -1, 1.0, A, 1, 3, 0, 1.0, C, 1, 3, 0 );
	}, RangeError );
});

test( 'zherk: signed zeros at the mixed real/complex sites (upper, conjugate-transpose), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	const A = new Complex128Array( [ 2, 0.5, 0, -1, 0.5, 2, 2, -0 ] );
	const C = new Complex128Array( [ 1, 1, 1, 1, 0.5, 0, 0.5, -0 ] );
	zherk( 'upper', 'conjugate-transpose', 2, 2, 0, A, 1, 2, 0, -1, C, 1, 2, 0 );
	assertReference( reinterpret( C, 0 ), signedZerosUpperC.C, 'C' );
});

test( 'zherk: signed zeros at the mixed real/complex sites (lower, conjugate-transpose), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	const A = new Complex128Array( [ 1, -0, 0, -0, 0, 1, -0, -0 ] );
	const C = new Complex128Array( [ 2, 2, 2, 2, 0, -1, 0.5, -0 ] );
	zherk( 'lower', 'conjugate-transpose', 2, 2, -1, A, 1, 2, 0, 0, C, 1, 2, 0 );
	assertReference( reinterpret( C, 0 ), signedZerosLowerC.C, 'C' );
});

test( 'zherk: signed zeros at the mixed real/complex sites (lower, no-transpose), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	const A = new Complex128Array( [ 0.5, 0, -0, 0, -0, -1, 0, -1 ] );
	const C = new Complex128Array( [ 2, -1, 0, 0, -0, -0, 0.5, 0 ] );
	zherk( 'lower', 'no-transpose', 2, 2, -1, A, 1, 2, 0, -1, C, 1, 2, 0 );
	assertReference( reinterpret( C, 0 ), signedZerosLowerN.C, 'C' );
});

test( 'zherk: signed zeros at the mixed real/complex sites (upper, no-transpose), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	const A = new Complex128Array( [ 1, 2, 0, 1, -1, 1, 2, 2 ] );
	const C = new Complex128Array( [ 2, 2, 2, 0, 0.5, 0, 0, 2 ] );
	zherk( 'upper', 'no-transpose', 2, 2, 0, A, 1, 2, 0, -1, C, 1, 2, 0 );
	assertReference( reinterpret( C, 0 ), signedZerosUpperN.C, 'C' );
});


// ZERO SKIPS (ticket 0156) //

/**
* Returns the column-major `C` of the zero-skip cases: `C(k) = ( re*k, im*k )`, `k` one-based (the diagonal imaginary parts are garbage the reference ignores).
*
* @private
* @param {NonNegativeInteger} n - number of complex elements
* @param {number} re - real scale
* @param {number} im - imaginary scale
* @returns {Complex128Array} array
*/
function rampC( n, re, im ) {
	const out = new Float64Array( 2 * n );
	let k;
	for ( k = 1; k <= n; k++ ) {
		out[ 2 * ( k - 1 ) ] = re * k;
		out[ ( 2 * ( k - 1 ) ) + 1 ] = im * k;
	}
	return new Complex128Array( out.buffer );
}

/**
* Returns the interleaved column-major `A` of the register-tile sized zero-skip cases: `A(k,l) = ( 0.125*(k+2l) - 0.75, 0.0625*(k-l) )`, one-based.
*
* @private
* @param {NonNegativeInteger} N - number of rows
* @param {NonNegativeInteger} K - number of columns
* @returns {Float64Array} interleaved matrix
*/
function rampA( N, K ) {
	const A = new Float64Array( 2 * N * K );
	let p;
	let k;
	let l;
	for ( l = 1; l <= K; l++ ) {
		for ( k = 1; k <= N; k++ ) {
			p = 2 * ( ( k - 1 ) + ( ( l - 1 ) * N ) );
			A[ p ] = ( 0.125 * ( k + ( 2 * l ) ) ) - 0.75;
			A[ p + 1 ] = 0.0625 * ( k - l );
		}
	}
	return A;
}

/**
* Sets a one-based element of an interleaved column-major matrix to a real value.
*
* @private
* @param {Float64Array} A - interleaved matrix
* @param {PositiveInteger} k - one-based linear index
* @param {number} re - real part (the imaginary part is set to zero)
*/
function setA( A, k, re ) {
	A[ 2 * ( k - 1 ) ] = re;
	A[ ( 2 * ( k - 1 ) ) + 1 ] = 0.0;
}

/**
* Asserts a zero-skip case against its Fortran fixture.
*
* ## Notes
*
* -   In the reference-exact mode, bit for bit. Otherwise `lib/mixed.js` forms `alpha*DCONJG(A(J,L))` componentwise, so
*     an infinite `A(J,L)` gives `TEMP = (Inf, -0)` where gfortran's full complex product gives `(Inf, NaN)`: the
*     entries that this `TEMP` reaches are an infinity there and a NaN in the fixture (CONVENTIONS C6). Only those may
*     differ; every other entry, the skipped ones included, is compared by value.
*
* @private
* @param {Complex128Array} C - actual output
* @param {Array<string>} expected - expected IEEE 754 bit patterns
* @param {string} msg - assertion message
*/
function assertSkip( C, expected, msg ) {
	const v = reinterpret( C, 0 );
	const e = expected.slice();
	let i;
	if ( !EXACT ) {
		for ( i = 0; i < e.length; i++ ) {
			if ( e[ i ].slice( 1, 4 ) === 'FF8' && Math.abs( v[ i ] ) === Infinity ) {
				e[ i ] = toHex( v[ i ] );
			}
		}
	}
	assertReference( v, e, msg );
}

test( 'zherk: skip_upper_inf (a zero A(j,l) skips an Inf in A(i,l))', function t() {
	const A = new Complex128Array( [ Infinity, 0, 0, 0, 0, 0, 1, 1, 2, -1, 0.5, 0 ] );
	const C = rampC( 9, 0.5, 0.25 );
	strided( 'upper', 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, 1.0, C, 1, 3, 0 );
	assertSkip( C, skip_upper_inf.c, 'c' );
});

test( 'zherk: skip_upper_nan (NaN in an imaginary part; alpha = 2, beta = 0.5)', function t() {
	const A = new Complex128Array( [ 1, NaN, 0, 0, 0, 0, 1, 1, 2, -1, 0.5, 0 ] );
	const C = rampC( 9, 0.5, 0.25 );
	strided( 'upper', 'no-transpose', 3, 2, 2.0, A, 1, 3, 0, 0.5, C, 1, 3, 0 );
	assertSkip( C, skip_upper_nan.c, 'c' );
});

test( 'zherk: skip_lower_inf', function t() {
	const A = new Complex128Array( [ 0, 0, 0, 0, Infinity, 0, 1, 1, 2, -1, 0.5, 0 ] );
	const C = rampC( 9, 0.5, 0.25 );
	strided( 'lower', 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, 1.0, C, 1, 3, 0 );
	assertSkip( C, skip_lower_inf.c, 'c' );
});

test( 'zherk: skip_lower_nan (beta = 0)', function t() {
	const A = new Complex128Array( [ 1, 1, 2, -1, 0.5, 0, 0, 0, 0, 0, NaN, 0 ] );
	const C = rampC( 9, 0.5, 0.25 );
	strided( 'lower', 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, 0.0, C, 1, 3, 0 );
	assertSkip( C, skip_lower_nan.c, 'c' );
});

test( 'zherk: skip_alpha_inf (TEMP = alpha*conj(A(j,l)) is not formed for a zero A(j,l))', function t() {
	const A = new Complex128Array( [ 1, 0.5, 0, 0, 2, 0 ] );
	const C = rampC( 9, 0.5, 0.25 );
	strided( 'upper', 'no-transpose', 3, 1, Infinity, A, 1, 3, 0, 1.0, C, 1, 3, 0 );
	assertSkip( C, skip_alpha_inf.c, 'c' );
});

test( 'zherk: skip_alpha_inf_lower (beta = 0)', function t() {
	const A = new Complex128Array( [ 1, 0.5, 0, 0, 2, 0 ] );
	const C = rampC( 9, 0.5, 0.25 );
	strided( 'lower', 'no-transpose', 3, 1, Infinity, A, 1, 3, 0, 0.0, C, 1, 3, 0 );
	assertSkip( C, skip_alpha_inf_lower.c, 'c' );
});

test( 'zherk: skip_tiled_upper_inf (N = 9, column- and row-major A)', function t() {
	const A = rampA( 9, 3 );
	const Ar = new Float64Array( 54 );
	let C;
	let i;
	let l;
	setA( A, 10, Infinity );
	setA( A, 14, 0.0 );
	setA( A, 16, 0.0 );
	C = rampC( 81, 0.25, -0.125 );
	strided( 'upper', 'no-transpose', 9, 3, 0.5, new Complex128Array( A.buffer ), 1, 9, 0, 2.0, C, 1, 9, 0 );
	assertSkip( C, skip_tiled_upper_inf.c, 'c' );

	// The same A stored row-major (the fallback path honors the strides):
	for ( i = 0; i < 9; i++ ) {
		for ( l = 0; l < 3; l++ ) {
			Ar[ 2 * ( ( i * 3 ) + l ) ] = A[ 2 * ( i + ( l * 9 ) ) ];
			Ar[ ( 2 * ( ( i * 3 ) + l ) ) + 1 ] = A[ ( 2 * ( i + ( l * 9 ) ) ) + 1 ];
		}
	}
	C = rampC( 81, 0.25, -0.125 );
	strided( 'upper', 'no-transpose', 9, 3, 0.5, new Complex128Array( Ar.buffer ), 3, 1, 0, 2.0, C, 1, 9, 0 );
	assertSkip( C, skip_tiled_upper_inf.c, 'c (row-major A)' );
});

test( 'zherk: skip_tiled_lower_inf (N = 9; rows before the Inf row keep the tiled diagonal)', function t() {
	const A = rampA( 9, 3 );
	setA( A, 6, Infinity );
	setA( A, 1, 0.0 );
	setA( A, 3, 0.0 );
	const C = rampC( 81, 0.25, -0.125 );
	strided( 'lower', 'no-transpose', 9, 3, 0.5, new Complex128Array( A.buffer ), 1, 9, 0, 2.0, C, 1, 9, 0 );
	assertSkip( C, skip_tiled_lower_inf.c, 'c' );
});

test( 'zherk: skip_tiled_lower_nan (N = 9, padded and offset storage)', function t() {
	const A = rampA( 9, 3 );
	const Ap = new Float64Array( 2 * ( 3 + ( 11 * 3 ) ) ).fill( 7.0 );
	const Cp = new Float64Array( 2 * ( 2 + ( 10 * 9 ) ) ).fill( 99.0 );
	const C0 = reinterpret( rampC( 81, 0.25, -0.125 ), 0 );
	const out = new Float64Array( 162 );
	let p;
	let i;
	let j;
	setA( A, 27, NaN );
	setA( A, 20, 0.0 );
	setA( A, 24, 0.0 );
	for ( j = 0; j < 3; j++ ) {
		for ( i = 0; i < 9; i++ ) {
			p = 2 * ( 3 + i + ( j * 11 ) );
			Ap[ p ] = A[ 2 * ( i + ( j * 9 ) ) ];
			Ap[ p + 1 ] = A[ ( 2 * ( i + ( j * 9 ) ) ) + 1 ];
		}
	}
	for ( j = 0; j < 9; j++ ) {
		for ( i = 0; i < 9; i++ ) {
			p = 2 * ( 2 + i + ( j * 10 ) );
			Cp[ p ] = C0[ 2 * ( i + ( j * 9 ) ) ];
			Cp[ p + 1 ] = C0[ ( 2 * ( i + ( j * 9 ) ) ) + 1 ];
		}
	}
	strided( 'lower', 'no-transpose', 9, 3, 0.5, new Complex128Array( Ap.buffer ), 1, 11, 3, 2.0, new Complex128Array( Cp.buffer ), 1, 10, 2 );
	for ( j = 0; j < 9; j++ ) {
		for ( i = 0; i < 9; i++ ) {
			p = 2 * ( 2 + i + ( j * 10 ) );
			out[ 2 * ( i + ( j * 9 ) ) ] = Cp[ p ];
			out[ ( 2 * ( i + ( j * 9 ) ) ) + 1 ] = Cp[ p + 1 ];
		}
		assert.strictEqual( Cp[ 2 * ( 11 + ( j * 10 ) ) ], 99.0, 'padding row, column ' + j );
	}
	assertReference( out, skip_tiled_lower_nan.c, 'c' );
});

test( 'zherk: a nonfinite A with trans = conjugate-transpose has no skip (dot products), unchanged', function t() {
	const A = new Complex128Array( [ 0, 0, Infinity, 0 ] );
	const C = new Complex128Array( [ 1, 0, 2, 3, 9, 9, 4, 0 ] );
	const v = reinterpret( C, 0 );
	strided( 'lower', 'conjugate-transpose', 2, 1, 1.0, A, 1, 1, 0, 1.0, C, 1, 2, 0 );
	assert.strictEqual( v[ 0 ], 1.0, 'C(0,0)' );
	assert.ok( Number.isNaN( v[ 2 ] ) && Number.isNaN( v[ 3 ] ), 'C(1,0): 0*Inf' );
	assert.strictEqual( v[ 6 ], Infinity, 'C(1,1)' );
});


// K = 0 //

/**
* Runs the K = 0 cases of one (uplo, trans): alpha in {Inf, NaN, -1} times beta in {0, 1, 0.5}, on a 3x3 `C` holding -0, Inf and NaN; returns the nine results concatenated.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {string} trans - `'no-transpose'` or `'conjugate-transpose'`
* @returns {Float64Array} concatenated results
*/
function kZero( uplo, trans ) {
	const alphas = [ Infinity, NaN, -1.0 ];
	const betas = [ 0.0, 1.0, 0.5 ];
	const out = new Float64Array( 162 );
	const A = new Complex128Array( [ 1, 1, 1, 1, 1, 1 ] );
	let C;
	let i;
	let j;
	for ( i = 0; i < 3; i++ ) {
		for ( j = 0; j < 3; j++ ) {
			C = new Complex128Array( [ -0, 5, -0, -0, Infinity, -0, -0, -0, Infinity, NaN, NaN, 1, Infinity, -0, NaN, 1, 2, -0 ] );
			strided( uplo, trans, 3, 0, alphas[ i ], A, 1, 3, 0, betas[ j ], C, 1, 3, 0 );
			out.set( reinterpret( C, 0 ), 18 * ( ( i * 3 ) + j ) );
		}
	}
	return out;
}

/**
* Asserts the K = 0 cases against their Fortran fixture.
*
* ## Notes
*
* -   In the reference-exact mode, bit for bit. Otherwise `lib/mixed.js` forms `beta*C(i,j)` componentwise, so an
*     off-diagonal `C(i,j)` holding an infinity or NaN in one part keeps the other part where gfortran's full complex
*     product forms `0*Inf` or `0*NaN` (CONVENTIONS C6). Those cells (complex elements 2, 5, 6 and 7 of each 3x3
*     result) may then be NaN in the fixture only; every other value is compared by value.
*
* @private
* @param {Float64Array} actual - concatenated results
* @param {Array<string>} expected - expected IEEE 754 bit patterns
* @param {string} msg - assertion message
*/
function assertKZero( actual, expected, msg ) {
	const loose = [ 4, 5, 10, 11, 12, 13, 14, 15 ];
	const e = expected.slice();
	let i;
	if ( !EXACT ) {
		for ( i = 0; i < e.length; i++ ) {
			if ( loose.indexOf( i % 18 ) >= 0 && e[ i ].slice( 1, 4 ) === 'FF8' ) {
				e[ i ] = toHex( actual[ i ] );
			}
		}
	}
	assertReference( actual, e, msg );
}

test( 'zherk: K = 0, upper, no-transpose (C scaled by beta; alpha unused)', function t() {
	assertKZero( kZero( 'upper', 'no-transpose' ), k_zero_un.c, 'c' );
});

test( 'zherk: K = 0, lower, no-transpose', function t() {
	assertKZero( kZero( 'lower', 'no-transpose' ), k_zero_ln.c, 'c' );
});

test( 'zherk: K = 0, upper, conjugate-transpose (alpha*0 + beta*C: NaN for a non-finite alpha)', function t() {
	assertKZero( kZero( 'upper', 'conjugate-transpose' ), k_zero_uc.c, 'c' );
});

test( 'zherk: K = 0, lower, conjugate-transpose', function t() {
	assertKZero( kZero( 'lower', 'conjugate-transpose' ), k_zero_lc.c, 'c' );
});

test( 'zherk: skip_upper_inf with padded storage (the fallback leaves everything outside the triangle alone)', function t() {
	const ref = [ Infinity, 0, 0, 0, 0, 0, 1, 1, 2, -1, 0.5, 0 ];
	const Ap = new Float64Array( 2 * 4 * 2 ).fill( 7.0 );
	const Cp = new Float64Array( 2 * 4 * 4 ).fill( 99.0 );
	const C0 = reinterpret( rampC( 9, 0.5, 0.25 ), 0 );
	const out = new Float64Array( 18 );
	let p;
	let i;
	let j;
	for ( j = 0; j < 2; j++ ) {
		for ( i = 0; i < 3; i++ ) {
			Ap[ 2 * ( i + ( j * 4 ) ) ] = ref[ 2 * ( i + ( j * 3 ) ) ];
			Ap[ ( 2 * ( i + ( j * 4 ) ) ) + 1 ] = ref[ ( 2 * ( i + ( j * 3 ) ) ) + 1 ];
		}
	}
	for ( j = 0; j < 3; j++ ) {
		for ( i = 0; i < 3; i++ ) {
			Cp[ 2 * ( i + ( j * 4 ) ) ] = C0[ 2 * ( i + ( j * 3 ) ) ];
			Cp[ ( 2 * ( i + ( j * 4 ) ) ) + 1 ] = C0[ ( 2 * ( i + ( j * 3 ) ) ) + 1 ];
		}
	}
	strided( 'upper', 'no-transpose', 3, 2, 1.0, new Complex128Array( Ap.buffer ), 1, 4, 0, 1.0, new Complex128Array( Cp.buffer ), 1, 4, 0 );
	for ( j = 0; j < 3; j++ ) {
		for ( i = 0; i < 3; i++ ) {
			p = 2 * ( i + ( j * 4 ) );
			out[ 2 * ( i + ( j * 3 ) ) ] = Cp[ p ];
			out[ ( 2 * ( i + ( j * 3 ) ) ) + 1 ] = Cp[ p + 1 ];
		}
		assert.strictEqual( Cp[ 2 * ( 3 + ( j * 4 ) ) ], 99.0, 'padding row, column ' + j );
	}
	for ( i = 24; i < 32; i++ ) {
		assert.strictEqual( Cp[ i ], 99.0, 'padding column [' + i + ']' );
	}
	assertSkip( new Complex128Array( out.buffer ), skip_upper_inf.c, 'c' );
});

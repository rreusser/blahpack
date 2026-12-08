/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import { EXACT, assertReference, toHex, fromHex } from '../../../../test/harness/exact.js';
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
import reforder_lc_alpha0_6x3 from './fixtures/reforder_lc_alpha0_6x3.json' with { type: 'json' };
import reforder_ln_alpha0_7x3 from './fixtures/reforder_ln_alpha0_7x3.json' with { type: 'json' };
import reforder_ln_inflast_7x3 from './fixtures/reforder_ln_inflast_7x3.json' with { type: 'json' };
import reforder_ln_k0_6x0 from './fixtures/reforder_ln_k0_6x0.json' with { type: 'json' };
import reforder_ln_zerorow_9x4 from './fixtures/reforder_ln_zerorow_9x4.json' with { type: 'json' };
import reforder_uc_alpha0_6x3 from './fixtures/reforder_uc_alpha0_6x3.json' with { type: 'json' };
import reforder_un_alpha0_7x3 from './fixtures/reforder_un_alpha0_7x3.json' with { type: 'json' };
import reforder_un_inflast_7x3 from './fixtures/reforder_un_inflast_7x3.json' with { type: 'json' };
import reforder_un_zerorow_9x4 from './fixtures/reforder_un_zerorow_9x4.json' with { type: 'json' };
import reforder_lc_10x9 from './fixtures/reforder_lc_10x9.json' with { type: 'json' };
import reforder_lc_7x5 from './fixtures/reforder_lc_7x5.json' with { type: 'json' };
import reforder_lc_9x300 from './fixtures/reforder_lc_9x300.json' with { type: 'json' };
import reforder_ln_10x9 from './fixtures/reforder_ln_10x9.json' with { type: 'json' };
import reforder_ln_2x4 from './fixtures/reforder_ln_2x4.json' with { type: 'json' };
import reforder_ln_33x17 from './fixtures/reforder_ln_33x17.json' with { type: 'json' };
import reforder_ln_5x300 from './fixtures/reforder_ln_5x300.json' with { type: 'json' };
import reforder_ln_6x257 from './fixtures/reforder_ln_6x257.json' with { type: 'json' };
import reforder_ln_7x5 from './fixtures/reforder_ln_7x5.json' with { type: 'json' };
import reforder_ln_zeros_8x3 from './fixtures/reforder_ln_zeros_8x3.json' with { type: 'json' };
import reforder_ln_zeros_9x6 from './fixtures/reforder_ln_zeros_9x6.json' with { type: 'json' };
import reforder_uc_10x9 from './fixtures/reforder_uc_10x9.json' with { type: 'json' };
import reforder_uc_33x17 from './fixtures/reforder_uc_33x17.json' with { type: 'json' };
import reforder_uc_7x5 from './fixtures/reforder_uc_7x5.json' with { type: 'json' };
import reforder_uc_zeros_9x6 from './fixtures/reforder_uc_zeros_9x6.json' with { type: 'json' };
import reforder_un_10x9 from './fixtures/reforder_un_10x9.json' with { type: 'json' };
import reforder_un_1x3 from './fixtures/reforder_un_1x3.json' with { type: 'json' };
import reforder_un_33x17 from './fixtures/reforder_un_33x17.json' with { type: 'json' };
import reforder_un_5x300 from './fixtures/reforder_un_5x300.json' with { type: 'json' };
import reforder_un_6x257 from './fixtures/reforder_un_6x257.json' with { type: 'json' };
import reforder_un_7x5 from './fixtures/reforder_un_7x5.json' with { type: 'json' };
import reforder_un_zeros_8x3 from './fixtures/reforder_un_zeros_8x3.json' with { type: 'json' };
import reforder_un_zeros_9x6 from './fixtures/reforder_un_zeros_9x6.json' with { type: 'json' };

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


// REFERENCE ORDER (ticket 0133) //

/**
* Fills an array from a seed like the Fortran fixture program's `fill`: magnitudes 2^-12..2^12 mixed with near-cancelling +-(1 + k*2^-30), and with `zmode` 1 or 2 three in five values +-0.
*
* @private
* @param {NonNegativeInteger} n - number of doubles
* @param {Object} st - generator state (`st.seed` is updated)
* @param {integer} zmode - zero mode
* @returns {Float64Array} filled array
*/
function fill( n, st, zmode ) {
	const out = new Float64Array( n );
	let s, u, k;
	for ( k = 0; k < n; k++ ) {
		s = ( st.seed * 16807 ) % 2147483647;
		st.seed = s;
		u = s / 2147483647.0;
		if ( ( zmode === 1 || zmode === 2 ) && Math.floor( s / 5 ) % 5 < 3 ) {
			out[ k ] = ( s % 2 === 0 ) ? 0.0 : -0.0;
			continue;
		}
		switch ( Math.floor( s / 3 ) % 4 ) {
		case 0:
			out[ k ] = ( u - 0.5 ) * Math.pow( 2.0, ( Math.floor( s / 7 ) % 25 ) - 12 );
			break;
		case 1:
			out[ k ] = 1.0 + ( ( s % 97 ) * Math.pow( 2.0, -30 ) );
			break;
		case 2:
			out[ k ] = -( 1.0 + ( ( s % 89 ) * Math.pow( 2.0, -30 ) ) );
			break;
		default:
			out[ k ] = u - 0.5;
		}
	}
	return out;
}

/**
* Returns the strides and offset (in complex elements) of an `R`-by-`Cc` matrix in a named layout, and the storage length it needs.
*
* @private
* @param {string} layout - `'col'`, `'row'`, `'reversed'` (column-major, both dimensions reversed), `'general'` or `'padded'` (column-major, leading dimension `R+1`, a column of padding after the last; its unused slots hold finite values rather than NaN)
* @param {NonNegativeInteger} R - number of rows
* @param {NonNegativeInteger} Cc - number of columns
* @returns {Object} `{ s1, s2, off, len }`
*/
function layoutOf( layout, R, Cc ) {
	if ( layout === 'padded' ) {
		return { 's1': 1, 's2': R + 1, 'off': 1, 'len': 2 + ( ( R + 1 ) * ( Cc + 1 ) ) };
	}
	if ( layout === 'col' ) {
		return { 's1': 1, 's2': Math.max( R, 1 ), 'off': 0, 'len': R * Cc };
	}
	if ( layout === 'row' ) {
		return { 's1': Math.max( Cc, 1 ), 's2': 1, 'off': 0, 'len': R * Cc };
	}
	if ( layout === 'reversed' ) {
		return { 's1': -1, 's2': -Math.max( R, 1 ), 'off': Math.max( ( R * Cc ) - 1, 0 ), 'len': R * Cc };
	}
	return { 's1': 2, 's2': ( 2 * R ) + 3, 'off': 1, 'len': 2 + ( 2 * R ) + ( ( ( 2 * R ) + 3 ) * Cc ) };
}

/**
* Copies a logical column-major matrix (interleaved, leading dimension `ld`) into NaN-poisoned storage of a layout.
*
* @private
* @param {Float64Array} src - interleaved logical matrix
* @param {NonNegativeInteger} ld - leading dimension of `src` (in complex elements)
* @param {NonNegativeInteger} R - number of rows
* @param {NonNegativeInteger} Cc - number of columns
* @param {Object} lay - layout from `layoutOf`
* @param {number} pad - value of the unused slots
* @returns {Float64Array} storage
*/
function embed( src, ld, R, Cc, lay, pad ) {
	const out = new Float64Array( 2 * lay.len ).fill( pad );
	let p, q, i, j;
	for ( j = 0; j < Cc; j++ ) {
		for ( i = 0; i < R; i++ ) {
			p = 2 * ( lay.off + ( i * lay.s1 ) + ( j * lay.s2 ) );
			q = 2 * ( i + ( j * ld ) );
			out[ p ] = src[ q ];
			out[ p + 1 ] = src[ q + 1 ];
		}
	}
	return out;
}

/**
* Runs a reference-order fixture with `A` and `C` stored in a given layout (unused slots NaN, or finite for `'padded'`) and returns `C` as a logical column-major matrix; the unused slots of `C` must come back unchanged.
*
* @private
* @param {Object} tc - fixture
* @param {string} layout - layout name (see `layoutOf`)
* @returns {Float64Array} interleaved `C`
*/
function runReference( tc, layout ) {
	const st = {
		'seed': tc.seed
	};
	const nra = ( tc.trans === 'N' ) ? tc.N : tc.K;
	const nca = ( tc.trans === 'N' ) ? tc.K : tc.N;
	const A0 = fill( 2 * tc.lda * nca, st, tc.zmode );
	const C0 = fill( 2 * tc.N * tc.N, st, tc.zmode );
	const la = layoutOf( layout, nra, nca );
	const lc = layoutOf( layout, tc.N, tc.N );
	const out = new Float64Array( 2 * tc.N * tc.N );
	const pad = ( layout === 'padded' ) ? 0.375 : NaN;
	const inC = new Uint8Array( 2 * lc.len );
	let Cs, p, i, j;
	if ( tc.zmode === 2 ) {
		for ( j = 0; j < nca; j++ ) {
			A0[ 2 * ( 2 + ( j * tc.lda ) ) ] = 0.0;
			A0[ ( 2 * ( 2 + ( j * tc.lda ) ) ) + 1 ] = -0.0;
			A0[ 2 * ( 5 + ( j * tc.lda ) ) ] = -0.0;
			A0[ ( 2 * ( 5 + ( j * tc.lda ) ) ) + 1 ] = 0.0;
		}
		C0[ 2 * ( 2 + ( 2 * tc.N ) ) ] = ( fromHex( tc.beta[ 0 ] ) === 1.0 ) ? -0.0 : 0.0;
		C0[ 2 * ( 5 + ( 5 * tc.N ) ) ] = C0[ 2 * ( 2 + ( 2 * tc.N ) ) ];
		for ( j = 0; j < nca; j++ ) {
			A0[ 2 * ( 3 + ( j * tc.lda ) ) ] = 0.0;
			A0[ ( 2 * ( 3 + ( j * tc.lda ) ) ) + 1 ] = 0.0;
		}
		A0[ 6 ] = 1.0;
		C0[ 2 * ( 3 + ( 3 * tc.N ) ) ] = -fromHex( tc.alpha[ 0 ] ) / fromHex( tc.beta[ 0 ] );
	} else if ( tc.zmode === 3 ) {
		A0[ 2 * ( tc.N - 1 ) ] = Infinity;
	}
	if ( tc.A ) {
		assertReference( A0, tc.A, tc.name + ': generated A' );
		assertReference( C0, tc.C0, tc.name + ': generated C' );
	}
	Cs = embed( C0, tc.N, tc.N, tc.N, lc, pad );
	strided( ( tc.uplo === 'U' ) ? 'upper' : 'lower', ( tc.trans === 'N' ) ? 'no-transpose' : 'conjugate-transpose', tc.N, tc.K, fromHex( tc.alpha[ 0 ] ), new Complex128Array( embed( A0, tc.lda, nra, nca, la, pad ).buffer ), la.s1, la.s2, la.off, fromHex( tc.beta[ 0 ] ), new Complex128Array( Cs.buffer ), lc.s1, lc.s2, lc.off ); // eslint-disable-line max-len
	for ( j = 0; j < tc.N; j++ ) {
		for ( i = 0; i < tc.N; i++ ) {
			p = 2 * ( lc.off + ( i * lc.s1 ) + ( j * lc.s2 ) );
			out[ 2 * ( i + ( j * tc.N ) ) ] = Cs[ p ];
			out[ ( 2 * ( i + ( j * tc.N ) ) ) + 1 ] = Cs[ p + 1 ];
			inC[ p ] = 1;
			inC[ p + 1 ] = 1;
		}
	}
	for ( i = 0; i < Cs.length; i++ ) {
		if ( !inC[ i ] ) {
			assert.ok( Object.is( Cs[ i ], pad ), tc.name + ' ' + layout + ': C storage outside the matrix, [' + i + ']' );
		}
	}
	return out;
}

/**
* Asserts that reference-order fixtures give gfortran's bits in every layout.
*
* ## Notes
*
* -   Outside the reference-exact mode, `lib/mixed.js` forms `alpha*DCONJG(A(J,L))` and `beta*C(I,J)` componentwise,
*     which can change the sign of a zero (`assertReference` then compares by value) and, with an infinite `A(j,l)`,
*     gives `TEMP = (Inf, -0)` where gfortran has `(Inf, NaN)`: a NaN in the fixture may then be an infinity
*     (CONVENTIONS C6). The real parts of the diagonal involve no such product (a term is skipped exactly when
*     `A(j,l)` is zero), so their zeros are compared with their sign in both modes.
*
* @private
* @param {Array<Object>} cases - fixtures
*/
function checkLayouts( cases ) {
	const layouts = [ 'col', 'row', 'reversed', 'general', 'padded' ];
	let out, e, tc, k, m, i;
	for ( k = 0; k < cases.length; k++ ) {
		tc = cases[ k ];
		for ( m = 0; m < layouts.length; m++ ) {
			out = runReference( tc, layouts[ m ] );
			e = tc.C.slice();
			if ( !EXACT ) {
				for ( i = 0; i < e.length; i++ ) {
					if ( e[ i ].slice( 1, 4 ) === 'FF8' && Math.abs( out[ i ] ) === Infinity ) {
						e[ i ] = toHex( out[ i ] );
					}
				}
			}
			assertReference( out, e, tc.name + ' ' + layouts[ m ] );
			for ( i = 0; i < e.length; i += ( 2 * tc.N ) + 2 ) {
				if ( !Number.isNaN( out[ i ] ) ) {
					assert.ok( Object.is( out[ i ], fromHex( e[ i ] ) ), tc.name + ' ' + layouts[ m ] + ': diagonal [' + i + '], sign included' );
				}
			}
		}
	}
}

test( 'zherk: upper, no-transpose matches reference BLAS bit for bit in every layout', function t() {
	checkLayouts( [ reforder_un_10x9, reforder_un_1x3, reforder_un_33x17, reforder_un_5x300, reforder_un_6x257, reforder_un_7x5 ] ); // eslint-disable-line max-len
});

test( 'zherk: lower, no-transpose matches reference BLAS bit for bit in every layout', function t() {
	checkLayouts( [ reforder_ln_10x9, reforder_ln_2x4, reforder_ln_33x17, reforder_ln_5x300, reforder_ln_6x257, reforder_ln_7x5 ] ); // eslint-disable-line max-len
});

test( 'zherk: conjugate-transpose matches reference BLAS bit for bit in every layout', function t() {
	checkLayouts( [ reforder_uc_10x9, reforder_uc_33x17, reforder_uc_7x5, reforder_lc_10x9, reforder_lc_7x5, reforder_lc_9x300 ] ); // eslint-disable-line max-len
});

test( 'zherk: a zero A(j,l), skipped by the reference, leaves the sign of a zero result as the reference does', function t() {
	checkLayouts( [ reforder_ln_zeros_8x3, reforder_ln_zeros_9x6, reforder_uc_zeros_9x6, reforder_un_zeros_8x3, reforder_un_zeros_9x6 ] ); // eslint-disable-line max-len
});

test( 'zherk: a zero row of A gives a zero diagonal entry whose sign the reference skips decide', function t() {
	checkLayouts( [ reforder_un_zerorow_9x4, reforder_ln_zerorow_9x4 ] );
});

test( 'zherk: an infinity in the last row of A (N odd) takes the skips of the reference', function t() {
	checkLayouts( [ reforder_un_inflast_7x3, reforder_ln_inflast_7x3 ] );
});

test( 'zherk: alpha = 0, or K = 0 with no-transpose, scales C by beta in every layout', function t() {
	checkLayouts( [ reforder_un_alpha0_7x3, reforder_ln_alpha0_7x3, reforder_uc_alpha0_6x3, reforder_lc_alpha0_6x3, reforder_ln_k0_6x0 ] ); // eslint-disable-line max-len
});

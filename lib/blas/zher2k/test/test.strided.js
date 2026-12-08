/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import { assertReference, fromHex, toHex, EXACT } from '../../../../test/harness/exact.js';
import zher2k from './../lib/strided.js';
const strided = zher2k;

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
import k_zero_beta_scale from './fixtures/k_zero_beta_scale.json' with { type: 'json' };
import k_zero_beta_one from './fixtures/k_zero_beta_one.json' with { type: 'json' };
import upper_c_beta_half from './fixtures/upper_c_beta_half.json' with { type: 'json' };
import lower_c_beta_half from './fixtures/lower_c_beta_half.json' with { type: 'json' };
import upper_n_real_alpha from './fixtures/upper_n_real_alpha.json' with { type: 'json' };
import signedZerosUpperN from './fixtures/signed_zeros_upper_n.json' with { type: 'json' };
import signedZerosLowerN from './fixtures/signed_zeros_lower_n.json' with { type: 'json' };
import signedZerosLowerC from './fixtures/signed_zeros_lower_c.json' with { type: 'json' };
import signedZerosUpperC from './fixtures/signed_zeros_upper_c.json' with { type: 'json' };
import skipUpperInf from './fixtures/skip_upper_inf.json' with { type: 'json' };
import skipLowerNan from './fixtures/skip_lower_nan.json' with { type: 'json' };
import skipLowerInfB from './fixtures/skip_lower_inf_b.json' with { type: 'json' };
import skipSignedZeroUpper from './fixtures/skip_signed_zero_upper.json' with { type: 'json' };
import skipSignedZeroLower from './fixtures/skip_signed_zero_lower.json' with { type: 'json' };
import skipAlphaInf from './fixtures/skip_alpha_inf.json' with { type: 'json' };
import skipUpperInfBetaOne from './fixtures/skip_upper_inf_beta_one.json' with { type: 'json' };
import skipLowerInfBetaHalf from './fixtures/skip_lower_inf_beta_half.json' with { type: 'json' };
import kZeroSpecialUpperN from './fixtures/k_zero_special_upper_n.json' with { type: 'json' };
import kZeroSpecialLowerN from './fixtures/k_zero_special_lower_n.json' with { type: 'json' };
import kZeroSpecialUpperC from './fixtures/k_zero_special_upper_c.json' with { type: 'json' };
import kZeroSpecialLowerC from './fixtures/k_zero_special_lower_c.json' with { type: 'json' };
import reforder_un_7x5 from './fixtures/reforder_un_7x5.json' with { type: 'json' };
import reforder_ln_9x4 from './fixtures/reforder_ln_9x4.json' with { type: 'json' };
import reforder_un_6x5_skip from './fixtures/reforder_un_6x5_skip.json' with { type: 'json' };
import reforder_un_29x257 from './fixtures/reforder_un_29x257.json' with { type: 'json' };
import reforder_ln_30x7 from './fixtures/reforder_ln_30x7.json' with { type: 'json' };
import reforder_ln_29x6 from './fixtures/reforder_ln_29x6.json' with { type: 'json' };
import reforder_un_30x5_skip from './fixtures/reforder_un_30x5_skip.json' with { type: 'json' };
import reforder_ln_31x9_skip from './fixtures/reforder_ln_31x9_skip.json' with { type: 'json' };
import reforder_uc_7x9 from './fixtures/reforder_uc_7x9.json' with { type: 'json' };
import reforder_lc_10x17 from './fixtures/reforder_lc_10x17.json' with { type: 'json' };
import reforder_uc_29x33 from './fixtures/reforder_uc_29x33.json' with { type: 'json' };
import reforder_lc_9x300 from './fixtures/reforder_lc_9x300.json' with { type: 'json' };
import reforder_un_5x3_beta0 from './fixtures/reforder_un_5x3_beta0.json' with { type: 'json' };
import reforder_ln_6x4_beta0 from './fixtures/reforder_ln_6x4_beta0.json' with { type: 'json' };
import reforder_un_29x4_nonfinite from './fixtures/reforder_un_29x4_nonfinite.json' with { type: 'json' };
import reforder_ln_28x3_nonfinite from './fixtures/reforder_ln_28x3_nonfinite.json' with { type: 'json' };
import reforder_un_28x2_alpha_inf from './fixtures/reforder_un_28x2_alpha_inf.json' with { type: 'json' };
import reforder_ln_29x3_alpha_nan from './fixtures/reforder_ln_29x3_alpha_nan.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two arrays are element-wise equal (by value, +0 equal to -0).
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {string} msg - assertion message
*/
function assertArrayEqual( actual, expected, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( actual[ i ] === expected[ i ], msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
	}
}

// Common input data: A is 3x2 (trans = 'no-transpose') or 2x3 (trans = 'conjugate-transpose'), B likewise // eslint-disable-line max-len
// A col-major: A(1,1)=(1,2) A(2,1)=(3,4) A(3,1)=(5,6) A(1,2)=(7,8) A(2,2)=(9,10) A(3,2)=(11,12) // eslint-disable-line max-len
const A_N_data = [ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 ]; // interleaved re/im for 3x2 // eslint-disable-line max-len
const B_N_data = [ 0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5, 9.5, 10.5, 11.5 ];

// For trans = 'conjugate-transpose': A is 2x3, same values laid out as 2x3 col-major // eslint-disable-line max-len

// A(1,1)=(1,2) A(2,1)=(3,4) A(1,2)=(5,6) A(2,2)=(7,8) A(1,3)=(9,10) A(2,3)=(11,12) // eslint-disable-line max-len
const A_C_data = [ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 ]; // same raw data, different shape // eslint-disable-line max-len
const B_C_data = [ 0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5, 9.5, 10.5, 11.5 ];

/**
* MakeA_N.
*
* @private
* @returns {*} result
*/
function makeA_N( ) {
	return new Complex128Array( A_N_data );
}
/**
* MakeB_N.
*
* @private
* @returns {*} result
*/
function makeB_N( ) {
	return new Complex128Array( B_N_data );
}
/**
* MakeA_C.
*
* @private
* @returns {*} result
*/
function makeA_C( ) {
	return new Complex128Array( A_C_data );
}
/**
* MakeB_C.
*
* @private
* @returns {*} result
*/
function makeB_C( ) {
	return new Complex128Array( B_C_data );
}

/**
* MakeC_identity.
*
* @private
* @returns {*} result
*/
function makeC_identity() {
	// 3x3 col-major: C(1,1)=1, C(2,2)=1, C(3,3)=1, rest=0
	return new Complex128Array( [ 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0 ] ); // eslint-disable-line max-len
}

/**
* MakeC_junk.
*
* @private
* @returns {*} result
*/
function makeC_junk() {
	// 3x3 with diagonal = 99
	return new Complex128Array( [ 99, 0, 0, 0, 0, 0, 0, 0, 99, 0, 0, 0, 0, 0, 0, 0, 99, 0 ] ); // eslint-disable-line max-len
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

/**
* Runs a `k_zero_special_*` Fortran case (N = 3, K = 0, C holding -0, Inf and NaN in both parts and both triangles, every alpha in {(Inf,0), (NaN,0), (2.5,-1.5), (-2.5,0.5), (0,Inf)} times every beta in {0, 1, 0.5, -1}) with C column-major and row-major, and compares each result with the fixture.
*
* With beta = 0.5 or -1 the result holds beta*C(i,j) for an off-diagonal C(i,j) with an Inf or NaN part, a mixed real/complex product that gfortran evaluates as a full complex one; unless a non-finite alpha (conjugate-transpose) makes the whole block NaN, those blocks are compared only in the reference-exact mode (ticket 0152).
*
* @private
* @param {string} uplo - triangle
* @param {string} trans - transpose operation
* @param {Object} tc - fixture
*/
function kZeroSpecial( uplo, trans, tc ) {
	const alphas = [ [ Infinity, 0.0 ], [ NaN, 0.0 ], [ 2.5, -1.5 ], [ -2.5, 0.5 ], [ 0.0, Infinity ] ];
	const betas = [ 0.0, 1.0, 0.5, -1.0 ];
	const init = [ -0.0, Infinity, Infinity, -0.0, NaN, Infinity, NaN, 3.0, Infinity, NaN, -0.0, NaN, 3.0, -0.0, -0.0, 0.5, 0.5, -0.0 ];
	const A = new Complex128Array( 9 );
	let alpha;
	let off;
	let Cv;
	let C;
	let a;
	let b;
	let i;
	let j;
	for ( a = 0; a < alphas.length; a++ ) {
		alpha = new Complex128( alphas[ a ][ 0 ], alphas[ a ][ 1 ] );
		for ( b = 0; b < betas.length; b++ ) {
			off = 18 * ( b + ( 4 * a ) );
			if ( !EXACT && betas[ b ] !== 0.0 && betas[ b ] !== 1.0 && ( trans === 'no-transpose' || ( Number.isFinite( alphas[ a ][ 0 ] ) && Number.isFinite( alphas[ a ][ 1 ] ) ) ) ) { // eslint-disable-line max-len
				continue;
			}
			C = new Complex128Array( init );
			strided( uplo, trans, 3, 0, alpha, A, 1, 3, 0, A, 1, 3, 0, betas[ b ], C, 1, 3, 0 );
			assertReference( reinterpret( C, 0 ), tc.C.slice( off, off + 18 ), 'column-major, alpha ' + a + ', beta ' + b );

			Cv = new Float64Array( 18 );
			for ( j = 0; j < 3; j++ ) {
				for ( i = 0; i < 3; i++ ) {
					Cv[ 2 * ( ( i * 3 ) + j ) ] = init[ 2 * ( i + ( j * 3 ) ) ];
					Cv[ ( 2 * ( ( i * 3 ) + j ) ) + 1 ] = init[ ( 2 * ( i + ( j * 3 ) ) ) + 1 ];
				}
			}
			C = new Complex128Array( Cv.buffer );
			strided( uplo, trans, 3, 0, alpha, A, 3, 1, 0, A, 3, 1, 0, betas[ b ], C, 3, 1, 0 );
			for ( j = 0; j < 3; j++ ) {
				for ( i = 0; i < 3; i++ ) {
					assertReference( [ Cv[ 2 * ( ( i * 3 ) + j ) ], Cv[ ( 2 * ( ( i * 3 ) + j ) ) + 1 ] ], tc.C.slice( off + ( 2 * ( i + ( j * 3 ) ) ), off + ( 2 * ( i + ( j * 3 ) ) ) + 2 ), 'row-major, alpha ' + a + ', beta ' + b ); // eslint-disable-line max-len
				}
			}
		}
	}
}

// TESTS //

test( 'zher2k: upper_N', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = upper_n;
	const A = makeA_N();
	const B = makeB_N();
	const C = makeC_identity();
	zher2k( 'upper', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zher2k: lower_N', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = lower_n;
	const A = makeA_N();
	const B = makeB_N();
	const C = makeC_identity();
	zher2k( 'lower', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zher2k: upper_C', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = upper_c;
	const A = makeA_C();
	const B = makeB_C();
	const C = makeC_identity();
	zher2k( 'upper', 'conjugate-transpose', 3, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zher2k: lower_C', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = lower_c;
	const A = makeA_C();
	const B = makeB_C();
	const C = makeC_identity();
	zher2k( 'lower', 'conjugate-transpose', 3, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zher2k: alpha_zero', function t() {
	const alpha = new Complex128( 0.0, 0.0 );
	const tc = alpha_zero;
	const A = makeA_N();
	const B = makeB_N();
	const C = new Complex128Array( [ 2, 0, 0, 0, 0, 0, 3, 1, 4, 0, 0, 0, 5, 2, 6, 3, 7, 0 ] );
	zher2k( 'upper', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 2.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zher2k: alpha_zero_beta_zero', function t() {
	const alpha = new Complex128( 0.0, 0.0 );
	const tc = alpha_zero_beta_zero;
	const A = makeA_N();
	const B = makeB_N();
	const C = new Complex128Array( [ 5, 0, 0, 0, 0, 0, 6, 1, 7, 0, 0, 0, 8, 2, 9, 3, 10, 0 ] );
	zher2k( 'upper', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zher2k: alpha_zero_beta_zero_lower', function t() {
	const alpha = new Complex128( 0.0, 0.0 );
	const tc = alpha_zero_beta_zero_lower;
	const A = makeA_N();
	const B = makeB_N();
	const C = new Complex128Array( [ 5, 0, 6, 1, 7, 2, 0, 0, 8, 0, 9, 3, 0, 0, 0, 0, 10, 0 ] );
	zher2k( 'lower', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zher2k: alpha_zero_beta_scale_lower', function t() {
	const alpha = new Complex128( 0.0, 0.0 );
	const tc = alpha_zero_beta_scale_lower;
	const A = makeA_N();
	const B = makeB_N();
	const C = new Complex128Array( [ 2, 0, 3, 1, 5, 2, 0, 0, 4, 0, 6, 3, 0, 0, 0, 0, 7, 0 ] );
	zher2k( 'lower', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 3.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zher2k: beta_zero', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = beta_zero;
	const A = makeA_N();
	const B = makeB_N();
	const C = makeC_junk();
	zher2k( 'upper', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zher2k: upper_N_beta_half', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = upper_n_beta_half;
	const A = makeA_N();
	const B = makeB_N();
	const C = makeC_identity();
	zher2k( 'upper', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 0.5, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zher2k: lower_N_beta_zero', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = lower_n_beta_zero;
	const A = makeA_N();
	const B = makeB_N();
	const C = makeC_junk();
	zher2k( 'lower', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zher2k: lower_N_beta_half', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = lower_n_beta_half;
	const A = makeA_N();
	const B = makeB_N();
	const C = makeC_identity();
	zher2k( 'lower', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 0.5, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zher2k: upper_C_beta_zero', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = upper_c_beta_zero;
	const A = makeA_C();
	const B = makeB_C();
	const C = makeC_junk();
	zher2k( 'upper', 'conjugate-transpose', 3, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zher2k: lower_C_beta_zero', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = lower_c_beta_zero;
	const A = makeA_C();
	const B = makeB_C();
	const C = makeC_junk();
	zher2k( 'lower', 'conjugate-transpose', 3, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zher2k: n_zero', function t() {

	const C = makeC_identity();
	const A = makeA_N();
	const B = makeB_N();
	const alpha = new Complex128( 1.0, 0.0 );
	const result = zher2k( 'upper', 'no-transpose', 0, 2, alpha, A, 1, 1, 0, B, 1, 1, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assert.ok( result === C );
});

test( 'zher2k: k_zero_beta_scale', function t() {
	const alpha = new Complex128( 1.0, 0.0 );
	const tc = k_zero_beta_scale;
	const A = makeA_N();
	const B = makeB_N();
	const C = new Complex128Array( [ 2, 0, 0, 0, 0, 0, 3, 1, 4, 0, 0, 0, 5, 2, 6, 3, 7, 0 ] );
	zher2k( 'upper', 'no-transpose', 3, 0, alpha, A, 1, 3, 0, B, 1, 3, 0, 2.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zher2k: k_zero_beta_one', function t() {

	const tc = k_zero_beta_one;
	const A = makeA_N();
	const B = makeB_N();
	const C = new Complex128Array( [ 2, 0, 0, 0, 0, 0, 3, 1, 4, 0, 0, 0, 5, 2, 6, 3, 7, 0 ] ); // eslint-disable-line max-len
	const alpha = new Complex128( 1.0, 0.0 );
	const result = zher2k( 'upper', 'no-transpose', 3, 0, alpha, A, 1, 3, 0, B, 1, 3, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( result, 0 ) ), tc.c, 'c' );
});

test( 'zher2k: upper_C_beta_half', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = upper_c_beta_half;
	const A = makeA_C();
	const B = makeB_C();
	const C = makeC_identity();
	zher2k( 'upper', 'conjugate-transpose', 3, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, 0.5, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zher2k: lower_C_beta_half', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = lower_c_beta_half;
	const A = makeA_C();
	const B = makeB_C();
	const C = makeC_identity();
	zher2k( 'lower', 'conjugate-transpose', 3, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, 0.5, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zher2k: upper_N_real_alpha', function t() {
	const alpha = new Complex128( 1.0, 0.0 );
	const tc = upper_n_real_alpha;
	const A = makeA_N();
	const B = makeB_N();
	const C = makeC_identity();
	zher2k( 'upper', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayEqual( toArray( reinterpret( C, 0 ) ), tc.c, 'c' );
});

// NDARRAY VALIDATION TESTS //

test( 'strided: throws TypeError for invalid uplo', function t() {
	const alpha = new Complex128( 1.0, 0.0 );
	const A = new Complex128Array( 6 );
	const B = new Complex128Array( 6 );
	const C = new Complex128Array( 9 );
	assert.throws( function f() {
		strided( 'invalid', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'strided: throws TypeError for invalid trans', function t() {
	const alpha = new Complex128( 1.0, 0.0 );
	const A = new Complex128Array( 6 );
	const B = new Complex128Array( 6 );
	const C = new Complex128Array( 9 );
	assert.throws( function f() {
		strided( 'upper', 'invalid', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'strided: throws RangeError for negative N', function t() {
	const alpha = new Complex128( 1.0, 0.0 );
	const A = new Complex128Array( 6 );
	const B = new Complex128Array( 6 );
	const C = new Complex128Array( 9 );
	assert.throws( function f() {
		strided( 'upper', 'no-transpose', -1, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'strided: throws RangeError for negative K', function t() {
	const alpha = new Complex128( 1.0, 0.0 );
	const A = new Complex128Array( 6 );
	const B = new Complex128Array( 6 );
	const C = new Complex128Array( 9 );
	assert.throws( function f() {
		strided( 'upper', 'no-transpose', 3, -1, alpha, A, 1, 3, 0, B, 1, 3, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'zher2k: signed zeros at the mixed real/complex sites (upper, no-transpose), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	const A = new Complex128Array( [ 2, -1, -0, 1, -0, 2, 0, -0 ] );
	const B = new Complex128Array( [ -0, 1, 1, 1, 0, 0, 0.5, 0 ] );
	const C = new Complex128Array( [ -1, 0.5, 2, -0, 0, -0, 0.5, 2 ] );
	zher2k( 'upper', 'no-transpose', 2, 2, new Complex128( 0, -0 ), A, 1, 2, 0, B, 1, 2, 0, 0.5, C, 1, 2, 0 );
	assertReference( reinterpret( C, 0 ), signedZerosUpperN.C, 'C' );
});

test( 'zher2k: signed zeros at the mixed real/complex sites (lower, no-transpose), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	const A = new Complex128Array( [ -0, 1, 0, 1, 0, -1, -1, 1 ] );
	const B = new Complex128Array( [ 0, -0, 1, -0, -0, 2, 0.5, 0.5 ] );
	const C = new Complex128Array( [ -0, -0, 2, -0, 1, 0.5, -1, 2 ] );
	zher2k( 'lower', 'no-transpose', 2, 2, new Complex128( -0, 0 ), A, 1, 2, 0, B, 1, 2, 0, 0.5, C, 1, 2, 0 );
	assertReference( reinterpret( C, 0 ), signedZerosLowerN.C, 'C' );
});

test( 'zher2k: signed zeros at the mixed real/complex sites (lower, conjugate-transpose), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	const A = new Complex128Array( [ 1, -1, 0.5, 0, -1, 0.5, -1, 0 ] );
	const B = new Complex128Array( [ -0, 0, 1, 0.5, 2, 0, 2, 1 ] );
	const C = new Complex128Array( [ -1, -0, 0.5, 0, 0.5, 0.5, 0, 0 ] );
	zher2k( 'lower', 'conjugate-transpose', 2, 2, new Complex128( -0, -0 ), A, 1, 2, 0, B, 1, 2, 0, -1, C, 1, 2, 0 );
	assertReference( reinterpret( C, 0 ), signedZerosLowerC.C, 'C' );
});

test( 'zher2k: signed zeros at the mixed real/complex sites (upper, conjugate-transpose), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	const A = new Complex128Array( [ 2, 0, 1, -1, 1, 0, 0.5, 0 ] );
	const B = new Complex128Array( [ 0.5, -0, -1, -0, 0.5, -1, 1, 2 ] );
	const C = new Complex128Array( [ 2, -1, 0.5, 0, -0, -0, 0, 0 ] );
	zher2k( 'upper', 'conjugate-transpose', 2, 2, new Complex128( 0, 0 ), A, 1, 2, 0, B, 1, 2, 0, 0.5, C, 1, 2, 0 );
	assertReference( reinterpret( C, 0 ), signedZerosUpperC.C, 'C' );
});


// ZERO SKIPS (ticket 0156) //

test( 'zher2k: skip_upper_inf (Inf in A(1,1); column 2 is skipped for L=1 (A(2,1) = 0 and B(2,1) = 0); A(2,2) = (0,1) is not zero)', function t() {
	const A = new Complex128Array( [ Infinity, 0, 0, 0, 1, 2, 1, 1, 0, 1, 2, 0 ] );
	const B = new Complex128Array( [ 1, 0, 0, 0, 0, 1, 1, -1, 0, 0, 1, 1 ] );
	const C = new Complex128Array( [ 0.5, -0.25, 1, -0.5, 1.5, -0.75, 2, -1, 2.5, -1.25, 3, -1.5, 3.5, -1.75, 4, -2, 4.5, -2.25 ] );
	strided( 'upper', 'no-transpose', 3, 2, new Complex128( 1, 0.5 ), A, 1, 3, 0, B, 1, 3, 0, 1, C, 1, 3, 0 );
	assertReference( reinterpret( C, 0 ), skipUpperInf.C, 'C' );
});

test( 'zher2k: skip_lower_nan (NaN in A(3,2); column 1 is skipped for L=2 (A(1,2) = 0 and B(1,2) = 0))', function t() {
	const A = new Complex128Array( [ 1, 0, 1, -1, 2, 1, 0, 0, 0.5, 0, 1, NaN ] );
	const B = new Complex128Array( [ 0, 1, 1, 0, 1, 1, 0, 0, 2, 0, 0, 0 ] );
	const C = new Complex128Array( [ 0.25, 0.5, 0.5, 1, 0.75, 1.5, 1, 2, 1.25, 2.5, 1.5, 3, 1.75, 3.5, 2, 4, 2.25, 4.5 ] );
	strided( 'lower', 'no-transpose', 3, 2, new Complex128( 0.5, -1 ), A, 1, 3, 0, B, 1, 3, 0, 0.5, C, 1, 3, 0 );
	assertReference( reinterpret( C, 0 ), skipLowerNan.C, 'C' );
});

test( 'zher2k: skip_lower_inf_b (Inf in B(3,1); column 1 is skipped for L=1 (A(1,1) = B(1,1) = 0); A(2,1) = 0 but B(2,1) = (0,1) is not)', function t() {
	const A = new Complex128Array( [ 0, 0, 1, 0, 0, 0, 1, 1, 2, 0, 0, 1 ] );
	const B = new Complex128Array( [ 0, 0, 0, 1, Infinity, 0, 1, 0, 0, 0, 1, 0 ] );
	const C = new Complex128Array( [ 0.5, 0.25, 1, 0.5, 1.5, 0.75, 2, 1, 2.5, 1.25, 3, 1.5, 3.5, 1.75, 4, 2, 4.5, 2.25 ] );
	strided( 'lower', 'no-transpose', 3, 2, new Complex128( 1, 0 ), A, 1, 3, 0, B, 1, 3, 0, 1, C, 1, 3, 0 );
	assertReference( reinterpret( C, 0 ), skipLowerInfB.C, 'C' );
});

test( 'zher2k: skip_signed_zero_upper (row 2 of A and B is zero, so column 2 of C keeps its -0 parts)', function t() {
	const A = new Complex128Array( [ 1, 0, -0.0, 0, 2, -1, 0, 1, 0, -0.0, 1, 0 ] );
	const B = new Complex128Array( [ 1, 1, 0, -0.0, 1, 0, 2, 0, -0.0, -0.0, 0, -1 ] );
	const C = new Complex128Array( [ -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0 ] );
	strided( 'upper', 'no-transpose', 3, 2, new Complex128( 1, 0 ), A, 1, 3, 0, B, 1, 3, 0, 1, C, 1, 3, 0 );
	assertReference( reinterpret( C, 0 ), skipSignedZeroUpper.C, 'C' );
});

test( 'zher2k: skip_signed_zero_lower (row 1 of A and B is zero, so column 1 of C keeps its -0 parts)', function t() {
	const A = new Complex128Array( [ 0, -0.0, 1, 0, 2, 1, -0.0, 0, 1, -1, 0, 1 ] );
	const B = new Complex128Array( [ -0.0, 0, 0, 1, 1, 0, 0, 0, 1, 0, 2, 2 ] );
	const C = new Complex128Array( [ -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0, -0.0 ] );
	strided( 'lower', 'no-transpose', 3, 2, new Complex128( 1, 0 ), A, 1, 3, 0, B, 1, 3, 0, 1, C, 1, 3, 0 );
	assertReference( reinterpret( C, 0 ), skipSignedZeroLower.C, 'C' );
});

test( 'zher2k: skip_alpha_inf (no TEMP is formed for a zero A(J,L) and B(J,L))', function t() {
	const A = new Complex128Array( [ 1, 0, 0, 0, 2, 0 ] );
	const B = new Complex128Array( [ 1, 0, 0, 0, 1, 0 ] );
	const C = new Complex128Array( [ 0.5, 0.5, 1, 1, 1.5, 1.5, 2, 2, 2.5, 2.5, 3, 3, 3.5, 3.5, 4, 4, 4.5, 4.5 ] );
	strided( 'upper', 'no-transpose', 3, 1, new Complex128( Infinity, 0 ), A, 1, 3, 0, B, 1, 3, 0, 1, C, 1, 3, 0 );
	assertReference( reinterpret( C, 0 ), skipAlphaInf.C, 'C' );
});

test( 'zher2k: skip_upper_inf_beta_one (column 2 skipped for every L; its diagonal imaginary part is still set to 0)', function t() {
	const A = new Complex128Array( [ Infinity, 0, 0, 0, 1, 0, 1, 0, 0, 0, 1, 1 ] );
	const B = new Complex128Array( [ 1, 0, 0, 0, 1, 1, 0, 1, 0, 0, 2, 0 ] );
	const C = new Complex128Array( [ 0.5, 0.75, 1, 1.5, 1.5, 2.25, 2, 3, 2.5, 3.75, 3, 4.5, 3.5, 5.25, 4, 6, 4.5, 6.75 ] );
	strided( 'upper', 'no-transpose', 3, 2, new Complex128( 1, 0.5 ), A, 1, 3, 0, B, 1, 3, 0, 1, C, 1, 3, 0 );
	assertReference( reinterpret( C, 0 ), skipUpperInfBetaOne.C, 'C' );
});

test( 'zher2k: skip_lower_inf_beta_half (column 2 skipped for every L; its diagonal is BETA*DBLE(C(2,2)))', function t() {
	const A = new Complex128Array( [ 1, 0, 0, 0, Infinity, 0, 1, 1, 0, 0, 1, 0 ] );
	const B = new Complex128Array( [ 1, 1, 0, 0, 1, 0, 2, 0, 0, 0, 0, 1 ] );
	const C = new Complex128Array( [ 0.5, 0.75, 1, 1.5, 1.5, 2.25, 2, 3, 2.5, 3.75, 3, 4.5, 3.5, 5.25, 4, 6, 4.5, 6.75 ] );
	strided( 'lower', 'no-transpose', 3, 2, new Complex128( 1, 0.5 ), A, 1, 3, 0, B, 1, 3, 0, 0.5, C, 1, 3, 0 );
	assertReference( reinterpret( C, 0 ), skipLowerInfBetaHalf.C, 'C' );
});

test( 'zher2k: k_zero_special_upper_n (K = 0: C = beta*C on the triangle, real diagonal)', function t() {
	kZeroSpecial( 'upper', 'no-transpose', kZeroSpecialUpperN );
});

test( 'zher2k: k_zero_special_lower_n (K = 0: C = beta*C on the triangle, real diagonal)', function t() {
	kZeroSpecial( 'lower', 'no-transpose', kZeroSpecialLowerN );
});

test( 'zher2k: k_zero_special_upper_c (K = 0: the reference forms beta*C + alpha*0 + conj(alpha)*0, DBLE on the diagonal)', function t() {
	kZeroSpecial( 'upper', 'conjugate-transpose', kZeroSpecialUpperC );
});

test( 'zher2k: k_zero_special_lower_c (K = 0: the reference forms beta*C + alpha*0 + conj(alpha)*0, DBLE on the diagonal)', function t() {
	kZeroSpecial( 'lower', 'conjugate-transpose', kZeroSpecialLowerC );
});


// REFERENCE ORDER (ticket 0133) //

var UPLO = {
	'U': 'upper',
	'L': 'lower'
};
var TRANS = {
	'N': 'no-transpose',
	'C': 'conjugate-transpose'
};

/**
* Fills an array from a seed like the Fortran fixture program's `fill`: magnitudes 2^-12..2^12 mixed with near-cancelling +-(1 + k*2^-30).
*
* @private
* @param {NonNegativeInteger} n - number of doubles
* @param {Object} st - generator state (`st.seed` is updated)
* @returns {Float64Array} filled array
*/
function fill( n, st ) {
	const out = new Float64Array( n );
	let s, u, k;
	for ( k = 0; k < n; k++ ) {
		s = ( st.seed * 16807 ) % 2147483647;
		st.seed = s;
		u = s / 2147483647.0;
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
* Returns a reference-order fixture's inputs (interleaved doubles, column-major with leading dimensions `lda` and `ldc`), regenerated from its seed as the Fortran program does (and checked against the printed inputs when those are present).
*
* @private
* @param {Object} tc - fixture
* @returns {Object} `{ A, B, C, nra, ka }`
*/
function inputs( tc ) {
	let r, l, m, p;
	const nra = ( tc.trans === 'N' ) ? tc.N : tc.K;
	const ka = ( tc.trans === 'N' ) ? tc.K : tc.N;
	const st = {
		'seed': tc.seed
	};
	const A = fill( 2 * tc.lda * ka, st );
	const B = fill( 2 * tc.lda * ka, st );
	const C = fill( 2 * tc.ldc * tc.N, st );
	if ( tc.zmode & 1 ) {
		// A(r,l) = B(r,l) = 0 at row 4 for every l, and at row mod(7*l, N) + 1 for every even l; row and column 4 of C hold (-0, -0):
		for ( l = 1; l <= tc.K; l++ ) {
			for ( m = 1; m <= 2; m++ ) {
				if ( m === 1 ) {
					r = 4;
				} else if ( l % 2 === 0 ) {
					r = ( ( 7 * l ) % tc.N ) + 1;
				} else {
					continue;
				}
				p = 2 * ( r + ( ( l - 1 ) * tc.lda ) );
				A[ p - 2 ] = -0.0;
				A[ p - 1 ] = 0.0;
				B[ p - 2 ] = 0.0;
				B[ p - 1 ] = -0.0;
			}
		}
		for ( m = 1; m <= tc.N; m++ ) {
			p = 2 * ( m + ( 3 * tc.ldc ) );
			C[ p - 2 ] = -0.0;
			C[ p - 1 ] = -0.0;
			p = 2 * ( 4 + ( ( m - 1 ) * tc.ldc ) );
			C[ p - 2 ] = -0.0;
			C[ p - 1 ] = -0.0;
		}
	}
	if ( tc.zmode & 2 ) {
		// A(3,2) = (Inf, .) and B(min(5,N),1) = (., NaN):
		A[ 2 * ( 2 + tc.lda ) ] = Infinity;
		B[ ( 2 * ( Math.min( 5, tc.N ) - 1 ) ) + 1 ] = NaN;
	}
	if ( tc.A ) {
		assertReference( A, tc.A, tc.name + ': generated A' );
		assertReference( B, tc.B, tc.name + ': generated B' );
		assertReference( C, tc.C0, tc.name + ': generated C' );
	}
	return {
		'A': A,
		'B': B,
		'C': C,
		'nra': nra,
		'ka': ka
	};
}

/**
* Copies a column-major matrix (leading dimension `ld`) into storage of the given layout, unused slots set to `fillv`.
*
* @private
* @param {Float64Array} src - source (interleaved doubles)
* @param {NonNegativeInteger} ld - leading dimension of `src`
* @param {NonNegativeInteger} M - number of rows
* @param {NonNegativeInteger} N - number of columns
* @param {string} layout - `'col'`, `'row'`, `'reversed'` (row-major, rows in reverse) or `'general'`
* @param {number} fillv - value of the unused slots
* @returns {Object} `{ v, s1, s2, off }` (strides and offset in complex elements)
*/
function store( src, ld, M, N, layout, fillv ) {
	let off, s1, s2, v, i, j, p, q;
	if ( layout === 'col' ) {
		s1 = 1;
		s2 = M;
		off = 0;
	} else if ( layout === 'row' ) {
		s1 = N;
		s2 = 1;
		off = 0;
	} else if ( layout === 'reversed' ) {
		s1 = -N;
		s2 = 1;
		off = ( M - 1 ) * N;
	} else {
		s1 = 2;
		s2 = ( 2 * M ) + 3;
		off = 1;
	}
	v = new Float64Array( 2 * ( off + 1 + ( Math.abs( s1 ) * M ) + ( Math.abs( s2 ) * N ) ) ).fill( fillv );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			p = 2 * ( off + ( i * s1 ) + ( j * s2 ) );
			q = 2 * ( i + ( j * ld ) );
			v[ p ] = src[ q ];
			v[ p + 1 ] = src[ q + 1 ];
		}
	}
	return {
		'v': v,
		's1': s1,
		's2': s2,
		'off': off
	};
}

/**
* Runs a reference-order fixture with A, B and C stored in a given layout (unused slots of A and B NaN, of C a sentinel that must come back unchanged) and returns C's logical N x N entries and their expected bits.
*
* @private
* @param {Object} tc - fixture
* @param {string} layout - storage layout of A, B and C
* @returns {Object} `{ actual, expected }`
*/
function runReference( tc, layout ) {
	let i, j, p, q;
	const SENTINEL = 7.0;
	const inp = inputs( tc );
	const a = store( inp.A, tc.lda, inp.nra, inp.ka, layout, NaN );
	const b = store( inp.B, tc.lda, inp.nra, inp.ka, layout, NaN );
	const c = store( inp.C, tc.ldc, tc.N, tc.N, layout, SENTINEL );
	const used = new Uint8Array( c.v.length );
	strided( UPLO[ tc.uplo ], TRANS[ tc.trans ], tc.N, tc.K, new Complex128( fromHex( tc.alpha[ 0 ] ), fromHex( tc.alpha[ 1 ] ) ), new Complex128Array( a.v.buffer ), a.s1, a.s2, a.off, new Complex128Array( b.v.buffer ), b.s1, b.s2, b.off, fromHex( tc.beta[ 0 ] ), new Complex128Array( c.v.buffer ), c.s1, c.s2, c.off ); // eslint-disable-line max-len
	const actual = new Float64Array( 2 * tc.N * tc.N );
	const expected = [];
	for ( j = 0; j < tc.N; j++ ) {
		for ( i = 0; i < tc.N; i++ ) {
			p = 2 * ( c.off + ( i * c.s1 ) + ( j * c.s2 ) );
			q = 2 * ( i + ( j * tc.ldc ) );
			used[ p ] = 1;
			used[ p + 1 ] = 1;
			actual[ 2 * ( i + ( j * tc.N ) ) ] = c.v[ p ];
			actual[ ( 2 * ( i + ( j * tc.N ) ) ) + 1 ] = c.v[ p + 1 ];
			expected.push( tc.C[ q ], tc.C[ q + 1 ] );
		}
	}
	for ( i = 0; i < c.v.length; i++ ) {
		if ( !used[ i ] ) {
			assert.strictEqual( c.v[ i ], SENTINEL, tc.name + ' ' + layout + ': C storage outside the matrix changed at ' + i );
		}
	}
	return {
		'actual': actual,
		'expected': expected
	};
}

/**
* Asserts that reference-order fixtures give gfortran's bits in every layout. No-transpose with `beta = 1` has no mixed real/complex product, so there the bits (signs of zeros included) must match in the default mode too.
*
* @private
* @param {Array<Object>} cases - fixtures
*/
function checkLayouts( cases ) {
	let out, tc, k, m, i;
	const layouts = [ 'col', 'row', 'reversed', 'general' ];
	for ( k = 0; k < cases.length; k++ ) {
		tc = cases[ k ];
		for ( m = 0; m < layouts.length; m++ ) {
			out = runReference( tc, layouts[ m ] );
			assertReference( out.actual, out.expected, tc.name + ' ' + layouts[ m ] );
			if ( !EXACT && tc.trans === 'N' && fromHex( tc.beta[ 0 ] ) === 1.0 ) {
				for ( i = 0; i < out.expected.length; i++ ) {
					if ( !Number.isNaN( out.actual[ i ] ) ) {
						assert.strictEqual( toHex( out.actual[ i ] ), out.expected[ i ], tc.name + ' ' + layouts[ m ] + ': bits [' + i + ']' );
					}
				}
			}
		}
	}
}

test( 'zher2k: no-transpose matches reference BLAS bit for bit in every layout', function t() {
	checkLayouts( [ reforder_un_7x5, reforder_ln_9x4, reforder_un_5x3_beta0, reforder_ln_6x4_beta0, reforder_un_29x257, reforder_ln_30x7, reforder_ln_29x6 ] ); // eslint-disable-line max-len
});

test( 'zher2k: no-transpose skips a zero A(j,l), B(j,l) as the reference does, in every layout', function t() {
	checkLayouts( [ reforder_un_6x5_skip, reforder_un_30x5_skip, reforder_ln_31x9_skip ] ); // eslint-disable-line max-len
});

test( 'zher2k: no-transpose with Inf or NaN in A, B or alpha matches reference BLAS in every layout', function t() {
	checkLayouts( [ reforder_un_29x4_nonfinite, reforder_ln_28x3_nonfinite, reforder_un_28x2_alpha_inf, reforder_ln_29x3_alpha_nan ] ); // eslint-disable-line max-len
});

test( 'zher2k: conjugate transpose matches reference BLAS bit for bit in every layout', function t() {
	checkLayouts( [ reforder_uc_7x9, reforder_lc_10x17, reforder_uc_29x33, reforder_lc_9x300 ] ); // eslint-disable-line max-len
});

/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import { assertReference, EXACT } from '../../../../test/harness/exact.js';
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
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zher2k: lower_N', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = lower_n;
	const A = makeA_N();
	const B = makeB_N();
	const C = makeC_identity();
	zher2k( 'lower', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zher2k: upper_C', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = upper_c;
	const A = makeA_C();
	const B = makeB_C();
	const C = makeC_identity();
	zher2k( 'upper', 'conjugate-transpose', 3, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zher2k: lower_C', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = lower_c;
	const A = makeA_C();
	const B = makeB_C();
	const C = makeC_identity();
	zher2k( 'lower', 'conjugate-transpose', 3, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zher2k: alpha_zero', function t() {
	const alpha = new Complex128( 0.0, 0.0 );
	const tc = alpha_zero;
	const A = makeA_N();
	const B = makeB_N();
	const C = new Complex128Array( [ 2, 0, 0, 0, 0, 0, 3, 1, 4, 0, 0, 0, 5, 2, 6, 3, 7, 0 ] );
	zher2k( 'upper', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 2.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zher2k: alpha_zero_beta_zero', function t() {
	const alpha = new Complex128( 0.0, 0.0 );
	const tc = alpha_zero_beta_zero;
	const A = makeA_N();
	const B = makeB_N();
	const C = new Complex128Array( [ 5, 0, 0, 0, 0, 0, 6, 1, 7, 0, 0, 0, 8, 2, 9, 3, 10, 0 ] );
	zher2k( 'upper', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zher2k: alpha_zero_beta_zero_lower', function t() {
	const alpha = new Complex128( 0.0, 0.0 );
	const tc = alpha_zero_beta_zero_lower;
	const A = makeA_N();
	const B = makeB_N();
	const C = new Complex128Array( [ 5, 0, 6, 1, 7, 2, 0, 0, 8, 0, 9, 3, 0, 0, 0, 0, 10, 0 ] );
	zher2k( 'lower', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zher2k: alpha_zero_beta_scale_lower', function t() {
	const alpha = new Complex128( 0.0, 0.0 );
	const tc = alpha_zero_beta_scale_lower;
	const A = makeA_N();
	const B = makeB_N();
	const C = new Complex128Array( [ 2, 0, 3, 1, 5, 2, 0, 0, 4, 0, 6, 3, 0, 0, 0, 0, 7, 0 ] );
	zher2k( 'lower', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 3.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zher2k: beta_zero', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = beta_zero;
	const A = makeA_N();
	const B = makeB_N();
	const C = makeC_junk();
	zher2k( 'upper', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zher2k: upper_N_beta_half', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = upper_n_beta_half;
	const A = makeA_N();
	const B = makeB_N();
	const C = makeC_identity();
	zher2k( 'upper', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 0.5, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zher2k: lower_N_beta_zero', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = lower_n_beta_zero;
	const A = makeA_N();
	const B = makeB_N();
	const C = makeC_junk();
	zher2k( 'lower', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zher2k: lower_N_beta_half', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = lower_n_beta_half;
	const A = makeA_N();
	const B = makeB_N();
	const C = makeC_identity();
	zher2k( 'lower', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 0.5, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zher2k: upper_C_beta_zero', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = upper_c_beta_zero;
	const A = makeA_C();
	const B = makeB_C();
	const C = makeC_junk();
	zher2k( 'upper', 'conjugate-transpose', 3, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zher2k: lower_C_beta_zero', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = lower_c_beta_zero;
	const A = makeA_C();
	const B = makeB_C();
	const C = makeC_junk();
	zher2k( 'lower', 'conjugate-transpose', 3, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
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
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zher2k: k_zero_beta_one', function t() {

	const tc = k_zero_beta_one;
	const A = makeA_N();
	const B = makeB_N();
	const C = new Complex128Array( [ 2, 0, 0, 0, 0, 0, 3, 1, 4, 0, 0, 0, 5, 2, 6, 3, 7, 0 ] ); // eslint-disable-line max-len
	const alpha = new Complex128( 1.0, 0.0 );
	const result = zher2k( 'upper', 'no-transpose', 3, 0, alpha, A, 1, 3, 0, B, 1, 3, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( result, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zher2k: upper_C_beta_half', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = upper_c_beta_half;
	const A = makeA_C();
	const B = makeB_C();
	const C = makeC_identity();
	zher2k( 'upper', 'conjugate-transpose', 3, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, 0.5, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zher2k: lower_C_beta_half', function t() {
	const alpha = new Complex128( 2.0, 1.0 );
	const tc = lower_c_beta_half;
	const A = makeA_C();
	const B = makeB_C();
	const C = makeC_identity();
	zher2k( 'lower', 'conjugate-transpose', 3, 2, alpha, A, 1, 2, 0, B, 1, 2, 0, 0.5, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zher2k: upper_N_real_alpha', function t() {
	const alpha = new Complex128( 1.0, 0.0 );
	const tc = upper_n_real_alpha;
	const A = makeA_N();
	const B = makeB_N();
	const C = makeC_identity();
	zher2k( 'upper', 'no-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, 1.0, C, 1, 3, 0 ); // eslint-disable-line max-len
	assertArrayClose( toArray( reinterpret( C, 0 ) ), tc.c, 1e-14, 'c' );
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

/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dsyrk from './../lib/strided.js';
const strided = dsyrk;
import { assertReference, fromHex } from '../../../../test/harness/exact.js';

// FIXTURES //

import upper_n from './fixtures/upper_n.json' with { type: 'json' };
import lower_n from './fixtures/lower_n.json' with { type: 'json' };
import upper_t from './fixtures/upper_t.json' with { type: 'json' };
import lower_t from './fixtures/lower_t.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import beta_zero from './fixtures/beta_zero.json' with { type: 'json' };
import alpha_zero_beta_zero from './fixtures/alpha_zero_beta_zero.json' with { type: 'json' };
import alpha_zero_beta_zero_lower from './fixtures/alpha_zero_beta_zero_lower.json' with { type: 'json' };
import alpha_zero_beta_scale_upper from './fixtures/alpha_zero_beta_scale_upper.json' with { type: 'json' };
import alpha_zero_beta_scale_lower from './fixtures/alpha_zero_beta_scale_lower.json' with { type: 'json' };
import upper_n_beta_half from './fixtures/upper_n_beta_half.json' with { type: 'json' };
import lower_n_beta_zero from './fixtures/lower_n_beta_zero.json' with { type: 'json' };
import lower_n_beta_half from './fixtures/lower_n_beta_half.json' with { type: 'json' };
import skip_upper_inf from './fixtures/skip_upper_inf.json' with { type: 'json' };
import skip_upper_nan from './fixtures/skip_upper_nan.json' with { type: 'json' };
import skip_lower_inf from './fixtures/skip_lower_inf.json' with { type: 'json' };
import skip_lower_nan from './fixtures/skip_lower_nan.json' with { type: 'json' };
import skip_signed_zero_upper from './fixtures/skip_signed_zero_upper.json' with { type: 'json' };
import skip_signed_zero_lower from './fixtures/skip_signed_zero_lower.json' with { type: 'json' };
import skip_alpha_inf from './fixtures/skip_alpha_inf.json' with { type: 'json' };
import skip_tiled_upper_inf from './fixtures/skip_tiled_upper_inf.json' with { type: 'json' };
import skip_tiled_lower_nan from './fixtures/skip_tiled_lower_nan.json' with { type: 'json' };
import k_zero_special_upper_n from './fixtures/k_zero_special_upper_n.json' with { type: 'json' };
import k_zero_special_lower_n from './fixtures/k_zero_special_lower_n.json' with { type: 'json' };
import k_zero_special_upper_t from './fixtures/k_zero_special_upper_t.json' with { type: 'json' };
import k_zero_special_lower_t from './fixtures/k_zero_special_lower_t.json' with { type: 'json' };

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

/**
* Runs the `k_zero_special_*` Fortran cases: N = 3, K = 0, C (3x3) holding -0, Inf and NaN in both triangles, every alpha in {Inf, NaN, 2.5, -2.5} times every beta in {0, 1, 0.5, -1}, with C column-major and row-major.
*
* @private
* @param {string} uplo - triangle
* @param {string} trans - transpose operation
* @returns {Object} results: `col` and `row`, each the 16 C matrices concatenated in column-major order
*/
function kzero( uplo, trans ) {
	const alphas = [ Infinity, NaN, 2.5, -2.5 ];
	const betas = [ 0.0, 1.0, 0.5, -1.0 ];
	const init = [ -0.0, Infinity, NaN, NaN, Infinity, -0.0, 3.0, -0.0, 0.5 ];
	const col = [];
	const row = [];
	const A = new Float64Array( 9 );
	let C;
	let a;
	let b;
	let i;
	let j;
	for ( a = 0; a < alphas.length; a++ ) {
		for ( b = 0; b < betas.length; b++ ) {
			C = new Float64Array( init );
			strided( uplo, trans, 3, 0, alphas[ a ], A, 1, 3, 0, betas[ b ], C, 1, 3, 0 );
			for ( i = 0; i < 9; i++ ) {
				col.push( C[ i ] );
			}
			C = new Float64Array( 9 );
			for ( j = 0; j < 3; j++ ) {
				for ( i = 0; i < 3; i++ ) {
					C[ ( i * 3 ) + j ] = init[ i + ( j * 3 ) ];
				}
			}
			strided( uplo, trans, 3, 0, alphas[ a ], A, 3, 1, 0, betas[ b ], C, 3, 1, 0 );
			for ( j = 0; j < 3; j++ ) {
				for ( i = 0; i < 3; i++ ) {
					row.push( C[ ( i * 3 ) + j ] );
				}
			}
		}
	}
	return {
		'col': col,
		'row': row
	};
}

// TESTS //

test( 'dsyrk: upper_N', function t() {
	const tc = upper_n;

	// A is 3x2 col-major, C is 3x3
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const C = new Float64Array( [ 1, 0, 0, 0, 1, 0, 0, 0, 1 ] );
	dsyrk( 'upper', 'no-transpose', 3, 2, 2.0, A, 1, 3, 0, 1.0, C, 1, 3, 0 );
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyrk: lower_N', function t() {
	const tc = lower_n;
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const C = new Float64Array( [ 1, 0, 0, 0, 1, 0, 0, 0, 1 ] );
	dsyrk( 'lower', 'no-transpose', 3, 2, 2.0, A, 1, 3, 0, 1.0, C, 1, 3, 0 );
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyrk: upper_T', function t() {
	const tc = upper_t;

	// A is 2x3 col-major, C is 3x3
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const C = new Float64Array( [ 1, 0, 0, 0, 1, 0, 0, 0, 1 ] );
	dsyrk( 'upper', 'transpose', 3, 2, 2.0, A, 1, 2, 0, 1.0, C, 1, 3, 0 );
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyrk: lower_T', function t() {
	const tc = lower_t;
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const C = new Float64Array( [ 1, 0, 0, 0, 1, 0, 0, 0, 1 ] );
	dsyrk( 'lower', 'transpose', 3, 2, 2.0, A, 1, 2, 0, 1.0, C, 1, 3, 0 );
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyrk: alpha_zero', function t() {
	const tc = alpha_zero;
	const A = new Float64Array( 6 );
	const C = new Float64Array( [ 2, 0, 0, 3, 4, 0, 5, 6, 7 ] );
	dsyrk( 'upper', 'no-transpose', 3, 2, 0.0, A, 1, 3, 0, 2.0, C, 1, 3, 0 );
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyrk: beta_zero', function t() {
	const tc = beta_zero;
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const C = new Float64Array( [ 99, 0, 0, 0, 99, 0, 0, 0, 99 ] );
	dsyrk( 'upper', 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, 0.0, C, 1, 3, 0 );
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyrk: n_zero', function t() {

	const A = new Float64Array( 1 );
	const C = new Float64Array( 1 );
	const result = dsyrk( 'upper', 'no-transpose', 0, 2, 1.0, A, 1, 1, 0, 1.0, C, 1, 1, 0 ); // eslint-disable-line max-len
	assert.ok( result === C );
});

test( 'dsyrk: alpha_zero_beta_zero', function t() {
	const tc = alpha_zero_beta_zero;
	const A = new Float64Array( 6 );
	const C = new Float64Array( [ 5, 0, 0, 6, 7, 0, 8, 9, 10 ] );
	dsyrk( 'upper', 'no-transpose', 3, 2, 0.0, A, 1, 3, 0, 0.0, C, 1, 3, 0 );
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyrk: alpha_zero_beta_zero_lower', function t() {
	const tc = alpha_zero_beta_zero_lower;
	const A = new Float64Array( 6 );
	const C = new Float64Array( [ 5, 6, 7, 0, 8, 9, 0, 0, 10 ] );
	dsyrk( 'lower', 'no-transpose', 3, 2, 0.0, A, 1, 3, 0, 0.0, C, 1, 3, 0 );
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyrk: alpha_zero_beta_scale_upper', function t() {
	const tc = alpha_zero_beta_scale_upper;
	const A = new Float64Array( 6 );
	const C = new Float64Array( [ 2, 0, 0, 3, 4, 0, 5, 6, 7 ] );
	dsyrk( 'upper', 'no-transpose', 3, 2, 0.0, A, 1, 3, 0, 3.0, C, 1, 3, 0 );
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyrk: alpha_zero_beta_scale_lower', function t() {
	const tc = alpha_zero_beta_scale_lower;
	const A = new Float64Array( 6 );
	const C = new Float64Array( [ 2, 3, 5, 0, 4, 6, 0, 0, 7 ] );
	dsyrk( 'lower', 'no-transpose', 3, 2, 0.0, A, 1, 3, 0, 3.0, C, 1, 3, 0 );
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyrk: upper_N_beta_half', function t() {
	const tc = upper_n_beta_half;
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const C = new Float64Array( [ 1, 0, 0, 0, 1, 0, 0, 0, 1 ] );
	dsyrk( 'upper', 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, 0.5, C, 1, 3, 0 );
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyrk: lower_N_beta_zero', function t() {
	const tc = lower_n_beta_zero;
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const C = new Float64Array( [ 99, 0, 0, 0, 99, 0, 0, 0, 99 ] );
	dsyrk( 'lower', 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, 0.0, C, 1, 3, 0 );
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyrk: lower_N_beta_half', function t() {
	const tc = lower_n_beta_half;
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const C = new Float64Array( [ 1, 0, 0, 0, 1, 0, 0, 0, 1 ] );
	dsyrk( 'lower', 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, 0.5, C, 1, 3, 0 );
	assertArrayClose( toArray( C ), tc.c, 1e-14, 'c' );
});

test( 'dsyrk: upper_T_beta_zero', function t() {
	// Trans = 'transpose', uplo = 'upper', beta=0 to exercise line 167
	// A is 2x3 col-major (K=2, N=3), C is 3x3
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const C = new Float64Array( [ 99, 0, 0, 0, 99, 0, 0, 0, 99 ] );
	dsyrk( 'upper', 'transpose', 3, 2, 1.0, A, 1, 2, 0, 0.0, C, 1, 3, 0 );

	// C = alpha * A^T * A, upper only

	// A^T = [1 2; 3 4; 5 6], A = [1 3 5; 2 4 6] (col-major with stride 2)

	// C[0,0]=1*1+2*2=5, C[0,1]=1*3+2*4=11, C[0,2]=1*5+2*6=17

	// C[1,1]=3*3+4*4=25, C[1,2]=3*5+4*6=39, C[2,2]=5*5+6*6=61
	assertArrayClose( toArray( C ), [ 5, 0, 0, 11, 25, 0, 17, 39, 61 ], 1e-14, 'c' ); // eslint-disable-line max-len
});

test( 'dsyrk: lower_T_beta_zero', function t() {
	// Trans = 'transpose', uplo = 'lower', beta=0 to exercise line 181
	const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );
	const C = new Float64Array( [ 99, 0, 0, 0, 99, 0, 0, 0, 99 ] );
	dsyrk( 'lower', 'transpose', 3, 2, 1.0, A, 1, 2, 0, 0.0, C, 1, 3, 0 );

	// Same result as upper but in lower triangle
	assertArrayClose( toArray( C ), [ 5, 11, 17, 0, 25, 39, 0, 0, 61 ], 1e-14, 'c' ); // eslint-disable-line max-len
});

// NDARRAY VALIDATION TESTS //

test( 'strided: throws TypeError for invalid uplo', function t() {
	const A = new Float64Array( 6 );
	const C = new Float64Array( 9 );
	assert.throws( function f() {
		strided( 'invalid', 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, 1.0, C, 1, 3, 0 );
	}, TypeError );
});

test( 'strided: throws TypeError for invalid trans', function t() {
	const A = new Float64Array( 6 );
	const C = new Float64Array( 9 );
	assert.throws( function f() {
		strided( 'upper', 'invalid', 3, 2, 1.0, A, 1, 3, 0, 1.0, C, 1, 3, 0 );
	}, TypeError );
});

test( 'strided: throws RangeError for negative N', function t() {
	const A = new Float64Array( 6 );
	const C = new Float64Array( 9 );
	assert.throws( function f() {
		strided( 'upper', 'no-transpose', -1, 2, 1.0, A, 1, 3, 0, 1.0, C, 1, 3, 0 );
	}, RangeError );
});

test( 'strided: throws RangeError for negative K', function t() {
	const A = new Float64Array( 6 );
	const C = new Float64Array( 9 );
	assert.throws( function f() {
		strided( 'upper', 'no-transpose', 3, -1, 1.0, A, 1, 3, 0, 1.0, C, 1, 3, 0 );
	}, RangeError );
});

test( 'dsyrk: alpha_zero_beta_one is a no-op', function t() {
	const A = new Float64Array( 6 );
	const C = new Float64Array( [ 2, 3, 5, 7, 11, 13, 17, 19, 23 ] );
	dsyrk( 'upper', 'no-transpose', 3, 2, 0.0, A, 1, 3, 0, 1.0, C, 1, 3, 0 );
	assertArrayClose( toArray( C ), [ 2, 3, 5, 7, 11, 13, 17, 19, 23 ], 1e-14, 'c' ); // eslint-disable-line max-len
});

test( 'dsyrk: k_zero_beta_scale scales the triangle only', function t() {
	const A = new Float64Array( 1 );
	const C = new Float64Array( [ 2, 3, 5, 7, 11, 13, 17, 19, 23 ] );
	dsyrk( 'upper', 'no-transpose', 3, 0, 1.0, A, 1, 3, 0, 2.0, C, 1, 3, 0 );
	assertArrayClose( toArray( C ), [ 4, 3, 5, 14, 22, 13, 34, 38, 46 ], 1e-14, 'c' ); // eslint-disable-line max-len
});

// The tiled kernel has full 4x4 register tiles, a diagonal-straddling scalar
// fringe, and row/column remainder loops; N=9..12 with K=7 exercises all of
// them in both triangles, both transpose modes, and both storage orders.

/**
* Computes reference syrk with plain loops (triangle only).
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {string} trans - transpose mode
* @param {NonNegativeInteger} N - order of C
* @param {NonNegativeInteger} K - reduction dimension
* @param {number} alpha - scalar
* @param {Float64Array} A - input matrix
* @param {integer} sa1 - stride of first dimension
* @param {integer} sa2 - stride of second dimension
* @param {number} beta - scalar
* @param {Float64Array} C - output matrix (mutated)
* @param {integer} sc1 - stride of first dimension
* @param {integer} sc2 - stride of second dimension
* @returns {Float64Array} `C`
*/
function naiveSyrk( uplo, trans, N, K, alpha, A, sa1, sa2, beta, C, sc1, sc2 ) { // eslint-disable-line max-params
	let sum, i0, i1, i, j, l;
	const ar = ( trans === 'no-transpose' ) ? sa1 : sa2;
	const ak = ( trans === 'no-transpose' ) ? sa2 : sa1;
	for ( j = 0; j < N; j++ ) {
		i0 = ( uplo === 'upper' ) ? 0 : j;
		i1 = ( uplo === 'upper' ) ? j : N - 1;
		for ( i = i0; i <= i1; i++ ) {
			sum = 0.0;
			for ( l = 0; l < K; l++ ) {
				sum += A[ ( i * ar ) + ( l * ak ) ] * A[ ( j * ar ) + ( l * ak ) ];
			}
			C[ ( i * sc1 ) + ( j * sc2 ) ] = ( alpha * sum ) + ( beta * C[ ( i * sc1 ) + ( j * sc2 ) ] );
		}
	}
	return C;
}

test( 'dsyrk: tiled main loops + fringe + remainders (N=9..12, K=7, all uplo/trans, both layouts)', function t() {
	let expected, trans, uplo, act, sa1, sa2, sc1, sc2, An, Cn, lt, tr, up, RA;
	let SA, i, N;
	const K = 7;
	const uplos = [ 'upper', 'lower' ];
	const layouts = [ 'col', 'row' ];
	for ( N = 9; N <= 12; N++ ) {
		for ( up = 0; up < 2; up++ ) {
			for ( tr = 0; tr < 2; tr++ ) {
				for ( lt = 0; lt < 2; lt++ ) {
					uplo = uplos[ up ];
					trans = ( tr === 0 ) ? 'no-transpose' : 'transpose';
					RA = ( tr === 0 ) ? N : K;
					SA = ( tr === 0 ) ? K : N;
					sa1 = ( lt === 0 ) ? 1 : SA;
					sa2 = ( lt === 0 ) ? RA : 1;
					sc1 = ( lt === 0 ) ? 1 : N;
					sc2 = ( lt === 0 ) ? N : 1;
					An = new Float64Array( N * K );
					for ( i = 0; i < An.length; i++ ) {
						An[ i ] = Math.sin( i + 1.0 );
					}
					Cn = new Float64Array( N * N );
					for ( i = 0; i < Cn.length; i++ ) {
						Cn[ i ] = Math.cos( i + 0.5 );
					}
					act = new Float64Array( Cn );
					expected = naiveSyrk( uplo, trans, N, K, 0.7, An, sa1, sa2, 0.3, Cn, sc1, sc2 );
					strided( uplo, trans, N, K, 0.7, An, sa1, sa2, 0, 0.3, act, sc1, sc2, 0 );
					assertArrayClose( toArray( act ), toArray( expected ), 1.0e-12, 'N=' + N + ' ' + uplo + ' ' + trans + ' ' + layouts[ lt ] );
				}
			}
		}
	}
});


// ZERO SKIPS (ticket 0156) //

/**
* Returns the column-major `A` of the register-tile sized zero-skip cases (`A(k,l) = 0.125*(k+2l) - 0.75`, one-based).
*
* @private
* @param {NonNegativeInteger} N - number of rows
* @param {NonNegativeInteger} K - number of columns
* @returns {Float64Array} matrix
*/
function rampA( N, K ) {
	const A = new Float64Array( N * K );
	let k;
	let l;
	for ( l = 1; l <= K; l++ ) {
		for ( k = 1; k <= N; k++ ) {
			A[ ( k - 1 ) + ( ( l - 1 ) * N ) ] = ( 0.125 * ( k + ( 2 * l ) ) ) - 0.75;
		}
	}
	return A;
}

/**
* Returns an array filled with `scale*(i+1)` or with a constant.
*
* @private
* @param {NonNegativeInteger} n - length
* @param {number} scale - scale factor
* @param {number} [value] - constant fill value
* @returns {Float64Array} array
*/
function ramp( n, scale, value ) {
	const out = new Float64Array( n );
	let i;
	for ( i = 0; i < n; i++ ) {
		out[ i ] = ( value === void 0 ) ? scale * ( i + 1 ) : value;
	}
	return out;
}

/**
* Asserts equality by value (+0 equal to -0, any NaN equal to any NaN).
*
* @private
* @param {Collection<number>} actual - actual values
* @param {Array<string>} expected - expected IEEE 754 bit patterns
* @param {string} msg - assertion message
*/
function assertValues( actual, expected, msg ) {
	let e;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		e = fromHex( expected[ i ] );
		assert.ok( actual[ i ] === e || ( Number.isNaN( actual[ i ] ) && Number.isNaN( e ) ), msg + '[' + i + ']: expected ' + e + ', got ' + actual[ i ] );
	}
}

test( 'dsyrk: skip_upper_inf (a zero A(j,l) skips an Inf in A(i,l))', function t() {
	const A = new Float64Array( [ Infinity, 0, 2, 0, 1, 2, 3, 4 ] );
	const C = ramp( 16, 0.5 );
	strided( 'upper', 'no-transpose', 4, 2, 1.0, A, 1, 4, 0, 1.0, C, 1, 4, 0 );
	assertReference( C, skip_upper_inf.c, 'c' );
});

test( 'dsyrk: skip_upper_nan', function t() {
	const A = new Float64Array( [ NaN, 0, 2, 0, 1, 2, 3, 4 ] );
	const C = ramp( 16, 0.5 );
	strided( 'upper', 'no-transpose', 4, 2, 2.0, A, 1, 4, 0, 0.5, C, 1, 4, 0 );
	assertReference( C, skip_upper_nan.c, 'c' );
});

test( 'dsyrk: skip_lower_inf', function t() {
	const A = new Float64Array( [ 0, 2, 0, Infinity, 1, 2, 3, 4 ] );
	const C = ramp( 16, 0.5 );
	strided( 'lower', 'no-transpose', 4, 2, 1.0, A, 1, 4, 0, 1.0, C, 1, 4, 0 );
	assertReference( C, skip_lower_inf.c, 'c' );
});

test( 'dsyrk: skip_lower_nan (beta = 0)', function t() {
	const A = new Float64Array( [ 1, 2, 3, 4, 0, 2, 0, NaN ] );
	const C = ramp( 16, 0.5 );
	strided( 'lower', 'no-transpose', 4, 2, 1.0, A, 1, 4, 0, 0.0, C, 1, 4, 0 );
	assertReference( C, skip_lower_nan.c, 'c' );
});

test( 'dsyrk: skip_alpha_inf (TEMP = alpha*A(j,l) is not formed for a zero A(j,l))', function t() {
	const A = new Float64Array( [ 1, 0, 2 ] );
	const C = ramp( 9, 0.5 );
	strided( 'upper', 'no-transpose', 3, 1, Infinity, A, 1, 3, 0, 1.0, C, 1, 3, 0 );
	assertReference( C, skip_alpha_inf.c, 'c' );
});

test( 'dsyrk: skip_tiled_upper_inf (N = 9, column- and row-major)', function t() {
	const A = rampA( 9, 3 );
	A[ 9 ] = Infinity;
	A[ 13 ] = 0.0;
	A[ 15 ] = 0.0;
	let C = ramp( 81, 0.25 );
	strided( 'upper', 'no-transpose', 9, 3, 0.5, A, 1, 9, 0, 2.0, C, 1, 9, 0 );
	assertReference( C, skip_tiled_upper_inf.c, 'c' );

	// The same A stored row-major (the fallback path honors the strides):
	const Ar = new Float64Array( 27 );
	let i;
	let l;
	for ( i = 0; i < 9; i++ ) {
		for ( l = 0; l < 3; l++ ) {
			Ar[ ( i * 3 ) + l ] = A[ i + ( l * 9 ) ];
		}
	}
	C = ramp( 81, 0.25 );
	strided( 'upper', 'no-transpose', 9, 3, 0.5, Ar, 3, 1, 0, 2.0, C, 1, 9, 0 );
	assertReference( C, skip_tiled_upper_inf.c, 'c (row-major A)' );
});

test( 'dsyrk: skip_tiled_lower_nan (N = 9)', function t() {
	const A = rampA( 9, 3 );
	A[ 26 ] = NaN;
	A[ 19 ] = 0.0;
	A[ 23 ] = 0.0;
	const C = ramp( 81, 0.25 );
	strided( 'lower', 'no-transpose', 9, 3, 0.5, A, 1, 9, 0, 2.0, C, 1, 9, 0 );
	assertReference( C, skip_tiled_lower_nan.c, 'c' );
});

test( 'dsyrk: skip_signed_zero_upper (by value: the tiled kernel does not promise the sign of a zero, DIFFERENCES.md)', function t() {
	const A = new Float64Array( [ 1, 0, 2, 0, 3, -0, -1, 0 ] );
	const C = ramp( 16, 0, -0.0 );
	strided( 'upper', 'no-transpose', 4, 2, 1.0, A, 1, 4, 0, 1.0, C, 1, 4, 0 );
	assertValues( C, skip_signed_zero_upper.c, 'c' );
});

test( 'dsyrk: skip_signed_zero_lower (by value)', function t() {
	const A = new Float64Array( [ 0, 1, -0, 2, 0, -3, 0, 1 ] );
	const C = ramp( 16, 0, -0.0 );
	strided( 'lower', 'no-transpose', 4, 2, 1.0, A, 1, 4, 0, 1.0, C, 1, 4, 0 );
	assertValues( C, skip_signed_zero_lower.c, 'c' );
});

test( 'dsyrk: skip_upper_inf with padded storage (the fallback leaves everything outside the triangle alone)', function t() {
	const A = new Float64Array( 15 ).fill( 7.0 );
	const C = new Float64Array( 25 ).fill( 99.0 );
	const ref = [ Infinity, 0, 2, 0, 1, 2, 3, 4 ];
	const out = new Float64Array( 16 );
	let i;
	let j;
	for ( j = 0; j < 2; j++ ) {
		for ( i = 0; i < 4; i++ ) {
			A[ i + ( j * 5 ) ] = ref[ i + ( j * 4 ) ];
		}
	}
	for ( j = 0; j < 4; j++ ) {
		for ( i = 0; i < 4; i++ ) {
			C[ i + ( j * 5 ) ] = 0.5 * ( i + ( j * 4 ) + 1 );
		}
	}
	strided( 'upper', 'no-transpose', 4, 2, 1.0, A, 1, 5, 0, 1.0, C, 1, 5, 0 );
	for ( j = 0; j < 4; j++ ) {
		for ( i = 0; i < 4; i++ ) {
			out[ i + ( j * 4 ) ] = C[ i + ( j * 5 ) ];
		}
		assert.strictEqual( C[ 4 + ( j * 5 ) ], 99.0, 'padding row, column ' + j );
	}
	for ( i = 20; i < 25; i++ ) {
		assert.strictEqual( C[ i ], 99.0, 'padding column [' + i + ']' );
	}
	assertReference( out, skip_upper_inf.c, 'c' );
});

test( 'dsyrk: k_zero_special_upper_n (K = 0: C = beta*C on the triangle)', function t() {
	const out = kzero( 'upper', 'no-transpose' );
	assertReference( out.col, k_zero_special_upper_n.c, 'column-major' );
	assertReference( out.row, k_zero_special_upper_n.c, 'row-major' );
});

test( 'dsyrk: k_zero_special_upper_t (K = 0: the reference forms alpha*0 (+ beta*C))', function t() {
	const out = kzero( 'upper', 'transpose' );
	assertReference( out.col, k_zero_special_upper_t.c, 'column-major' );
	assertReference( out.row, k_zero_special_upper_t.c, 'row-major' );
});

test( 'dsyrk: k_zero_special_lower_n (K = 0: C = beta*C on the triangle)', function t() {
	const out = kzero( 'lower', 'no-transpose' );
	assertReference( out.col, k_zero_special_lower_n.c, 'column-major' );
	assertReference( out.row, k_zero_special_lower_n.c, 'row-major' );
});

test( 'dsyrk: k_zero_special_lower_t (K = 0: the reference forms alpha*0 (+ beta*C))', function t() {
	const out = kzero( 'lower', 'transpose' );
	assertReference( out.col, k_zero_special_lower_t.c, 'column-major' );
	assertReference( out.row, k_zero_special_lower_t.c, 'row-major' );
});

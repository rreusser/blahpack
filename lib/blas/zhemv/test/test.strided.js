/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import { assertReference, fromHex } from '../../../../test/harness/exact.js';
import zhemv from './../lib/strided.js';
const strided = zhemv;

// FIXTURES //

import upper_basic from './fixtures/upper_basic.json' with { type: 'json' };
import lower_basic from './fixtures/lower_basic.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import alpha_zero_beta_one from './fixtures/alpha_zero_beta_one.json' with { type: 'json' };
import alpha_zero_beta_scale from './fixtures/alpha_zero_beta_scale.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import upper_stride from './fixtures/upper_stride.json' with { type: 'json' };
import lower_stride from './fixtures/lower_stride.json' with { type: 'json' };
import complex_alpha_beta from './fixtures/complex_alpha_beta.json' with { type: 'json' };
import beta_zero from './fixtures/beta_zero.json' with { type: 'json' };
import signedZerosUpper from './fixtures/signed_zeros_upper.json' with { type: 'json' };
import signedZerosLower from './fixtures/signed_zeros_lower.json' with { type: 'json' };
import roundoff_u_33 from './fixtures/roundoff_u_33.json' with { type: 'json' };
import roundoff_u_34_neg from './fixtures/roundoff_u_34_neg.json' with { type: 'json' };
import roundoff_l_33 from './fixtures/roundoff_l_33.json' with { type: 'json' };
import roundoff_l_34_neg from './fixtures/roundoff_l_34_neg.json' with { type: 'json' };
import reforder_u_1 from './fixtures/reforder_u_1.json' with { type: 'json' };
import reforder_u_3 from './fixtures/reforder_u_3.json' with { type: 'json' };
import reforder_u_4 from './fixtures/reforder_u_4.json' with { type: 'json' };
import reforder_u_7 from './fixtures/reforder_u_7.json' with { type: 'json' };
import reforder_u_10_neg from './fixtures/reforder_u_10_neg.json' with { type: 'json' };
import reforder_u_13_neg from './fixtures/reforder_u_13_neg.json' with { type: 'json' };
import reforder_u_17 from './fixtures/reforder_u_17.json' with { type: 'json' };
import reforder_u_34 from './fixtures/reforder_u_34.json' with { type: 'json' };
import reforder_l_1 from './fixtures/reforder_l_1.json' with { type: 'json' };
import reforder_l_3 from './fixtures/reforder_l_3.json' with { type: 'json' };
import reforder_l_4 from './fixtures/reforder_l_4.json' with { type: 'json' };
import reforder_l_7 from './fixtures/reforder_l_7.json' with { type: 'json' };
import reforder_l_10_neg from './fixtures/reforder_l_10_neg.json' with { type: 'json' };
import reforder_l_13_neg from './fixtures/reforder_l_13_neg.json' with { type: 'json' };
import reforder_l_17 from './fixtures/reforder_l_17.json' with { type: 'json' };
import reforder_l_34 from './fixtures/reforder_l_34.json' with { type: 'json' };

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

test( 'zhemv: upper_basic (UPLO=U, N=3, alpha=(1,0), beta=(0,0))', function t() { // eslint-disable-line max-len

	const tc = upper_basic;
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
	const x = new Complex128Array( [ 1, 0, 0, 1, 1, 1 ] );
	const y = new Complex128Array( 3 );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const result = zhemv( 'upper', 3, alpha, A, 1, 3, 0, x, 1, 0, beta, y, 1, 0 );
	assert.strictEqual( result, y );
	assertArrayClose( toArray( reinterpret( y, 0 ) ), tc.y, 1e-14, 'y' );
});

test( 'zhemv: lower_basic (UPLO=L, N=3, alpha=(1,0), beta=(0,0))', function t() { // eslint-disable-line max-len

	const tc = lower_basic;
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
	const x = new Complex128Array( [ 1, 0, 0, 1, 1, 1 ] );
	const y = new Complex128Array( 3 );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const result = zhemv( 'lower', 3, alpha, A, 1, 3, 0, x, 1, 0, beta, y, 1, 0 );
	assert.strictEqual( result, y );
	assertArrayClose( toArray( reinterpret( y, 0 ) ), tc.y, 1e-14, 'y' );
});

test( 'zhemv: n_zero (N=0 quick return)', function t() {

	const tc = n_zero;
	const A = new Complex128Array( 0 );
	const x = new Complex128Array( 0 );
	const y = new Complex128Array( [ 99, 88 ] );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const result = zhemv( 'upper', 0, alpha, A, 1, 1, 0, x, 1, 0, beta, y, 1, 0 );
	assert.strictEqual( result, y );
	assertArrayClose( toArray( reinterpret( y, 0 ) ), tc.y, 1e-14, 'y' );
});

test( 'zhemv: alpha_zero_beta_one (alpha=0, beta=1 quick return)', function t() { // eslint-disable-line max-len

	const tc = alpha_zero_beta_one;
	const A = new Complex128Array( 4 );
	const x = new Complex128Array( [ 1, 0, 1, 0 ] );
	const y = new Complex128Array( [ 5, 6, 7, 8 ] );
	const alpha = new Complex128( 0, 0 );
	const beta = new Complex128( 1, 0 );
	const result = zhemv( 'upper', 2, alpha, A, 1, 2, 0, x, 1, 0, beta, y, 1, 0 );
	assert.strictEqual( result, y );
	assertArrayClose( toArray( reinterpret( y, 0 ) ), tc.y, 1e-14, 'y' );
});

test( 'zhemv: alpha_zero_beta_scale (alpha=0, beta=(2,1) — scale y only)', function t() { // eslint-disable-line max-len

	const tc = alpha_zero_beta_scale;
	const A = new Complex128Array( 4 );
	const x = new Complex128Array( [ 1, 0, 1, 0 ] );
	const y = new Complex128Array( [ 1, 0, 0, 1 ] );
	const alpha = new Complex128( 0, 0 );
	const beta = new Complex128( 2, 1 );
	const result = zhemv( 'upper', 2, alpha, A, 1, 2, 0, x, 1, 0, beta, y, 1, 0 );
	assert.strictEqual( result, y );
	assertArrayClose( toArray( reinterpret( y, 0 ) ), tc.y, 1e-14, 'y' );
});

test( 'zhemv: n_one (N=1)', function t() {

	const tc = n_one;
	const A = new Complex128Array( [ 5, 0 ] );
	const x = new Complex128Array( [ 2, 3 ] );
	const y = new Complex128Array( [ 1, 1 ] );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 1, 0 );
	const result = zhemv( 'upper', 1, alpha, A, 1, 1, 0, x, 1, 0, beta, y, 1, 0 );
	assert.strictEqual( result, y );
	assertArrayClose( toArray( reinterpret( y, 0 ) ), tc.y, 1e-14, 'y' );
});

test( 'zhemv: upper_stride (UPLO=U, incx=2, incy=2)', function t() {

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
	const y = new Complex128Array( 5 );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const result = zhemv( 'upper', 3, alpha, A, 1, 3, 0, x, 2, 0, beta, y, 2, 0 );
	assert.strictEqual( result, y );
	assertArrayClose( toArray( reinterpret( y, 0 ) ), tc.y, 1e-14, 'y' );
});

test( 'zhemv: lower_stride (UPLO=L, incx=2, incy=2)', function t() {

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
	const y = new Complex128Array( 5 );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const result = zhemv( 'lower', 3, alpha, A, 1, 3, 0, x, 2, 0, beta, y, 2, 0 );
	assert.strictEqual( result, y );
	assertArrayClose( toArray( reinterpret( y, 0 ) ), tc.y, 1e-14, 'y' );
});

test( 'zhemv: complex_alpha_beta (alpha=(2,1), beta=(1,-1))', function t() {

	const tc = complex_alpha_beta;
	const A = new Complex128Array([
		2,
		0,
		0,
		0,
		0,
		0,
		1,
		1
	]);
	const x = new Complex128Array( [ 1, 0, 1, 0 ] );
	const y = new Complex128Array( [ 1, 0, 0, 1 ] );
	const alpha = new Complex128( 2, 1 );
	const beta = new Complex128( 1, -1 );
	const result = zhemv( 'upper', 2, alpha, A, 1, 2, 0, x, 1, 0, beta, y, 1, 0 );
	assert.strictEqual( result, y );
	assertArrayClose( toArray( reinterpret( y, 0 ) ), tc.y, 1e-14, 'y' );
});

test( 'zhemv: beta_zero (beta=0 zeroes y first)', function t() {

	const tc = beta_zero;
	const A = new Complex128Array([
		1,
		0,
		0,
		0,
		1,
		1,
		2,
		0
	]);
	const x = new Complex128Array( [ 1, 0, 1, 0 ] );
	const y = new Complex128Array( [ 99, 99, 99, 99 ] );
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	const result = zhemv( 'upper', 2, alpha, A, 1, 2, 0, x, 1, 0, beta, y, 1, 0 );
	assert.strictEqual( result, y );
	assertArrayClose( toArray( reinterpret( y, 0 ) ), tc.y, 1e-14, 'y' );
});

// strided validation tests

test( 'zhemv: strided throws TypeError for invalid uplo', function t() {
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	assert.throws( function throws() {
		strided( 'invalid', 2, alpha, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 2 ), 1, 0, beta, new Complex128Array( 2 ), 1, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'zhemv: strided throws RangeError for negative N', function t() {
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	assert.throws( function throws() {
		strided( 'upper', -1, alpha, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 2 ), 1, 0, beta, new Complex128Array( 2 ), 1, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'zhemv: strided throws RangeError for zero strideX', function t() {
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	assert.throws( function throws() {
		strided( 'upper', 2, alpha, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 2 ), 0, 0, beta, new Complex128Array( 2 ), 1, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'zhemv: strided throws RangeError for zero strideY', function t() {
	const alpha = new Complex128( 1, 0 );
	const beta = new Complex128( 0, 0 );
	assert.throws( function throws() {
		strided( 'upper', 2, alpha, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 2 ), 1, 0, beta, new Complex128Array( 2 ), 0, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'zhemv: signed zeros at the mixed real/complex sites (upper), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	const A = new Complex128Array( [ 0, -0, 0, -0, -0, -1, -0, -1 ] );
	const x = new Complex128Array( [ -0, 1, -0, -1 ] );
	const y = new Complex128Array( [ -1, -1, -0, -0 ] );
	zhemv( 'upper', 2, new Complex128( -1, 0 ), A, 1, 2, 0, x, 1, 0, new Complex128( 1, 0 ), y, 1, 0 );
	assertReference( reinterpret( y, 0 ), signedZerosUpper.y, 'y' );
});

test( 'zhemv: signed zeros at the mixed real/complex sites (lower), bit for bit in the reference-exact mode (ticket 0152)', function t() {
	const A = new Complex128Array( [ -0, -1, 0, -0, 0, -0, 0, -1 ] );
	const x = new Complex128Array( [ -0, 0, -1, 0 ] );
	const y = new Complex128Array( [ 0, -0, 0, -0 ] );
	zhemv( 'lower', 2, new Complex128( -1, -0 ), A, 1, 2, 0, x, 1, 0, new Complex128( 1, 0 ), y, 1, 0 );
	assertReference( reinterpret( y, 0 ), signedZerosLower.y, 'y' );
});


// Reference order (ticket 0133): every layout of the same logical matrix gives gfortran's bits.

var UPLO = {
	'U': 'upper',
	'L': 'lower'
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
* Returns a reference-order fixture's inputs (interleaved doubles), regenerated from its seed and checked against the printed inputs when those are present.
*
* @private
* @param {Object} tc - fixture
* @returns {Object} `{ A, x, y0 }`
*/
function inputs( tc ) {
	const st = {
		'seed': tc.seed
	};
	const A = fill( 2 * tc.lda * tc.N, st );
	const x = fill( 2 * ( 1 + ( ( tc.N - 1 ) * Math.abs( tc.incx ) ) ), st );
	const y0 = fill( 2 * ( 1 + ( ( tc.N - 1 ) * Math.abs( tc.incy ) ) ), st );
	if ( tc.A ) {
		assertReference( A, tc.A, tc.name + ': generated A' );
		assertReference( x, tc.x, tc.name + ': generated x' );
		assertReference( y0, tc.y0, tc.name + ': generated y0' );
	}
	return {
		'A': A,
		'x': x,
		'y0': y0
	};
}

/**
* Runs a reference-order fixture with A's stored triangle in a given layout (every other slot NaN). `x` and `y` sit inside padding filled with a sentinel, and the padding of `y` must come back unchanged.
*
* @private
* @param {Object} tc - fixture
* @param {string} layout - `'col'`, `'row'`, `'reversed'` (row-major, rows in reverse) or `'general'`
* @returns {Float64Array} output `y` storage (interleaved doubles)
*/
function runReference( tc, layout ) {
	let off, sa1, sa2, A, i, j, p, q;
	const PAD = 8;
	const SENTINEL = 7.0;
	const N = tc.N;
	const inp = inputs( tc );
	const x = new Float64Array( inp.x.length + ( 2 * PAD ) ).fill( SENTINEL );
	const y = new Float64Array( inp.y0.length + ( 2 * PAD ) ).fill( SENTINEL );
	x.set( inp.x, PAD );
	y.set( inp.y0, PAD );
	if ( layout === 'col' ) {
		sa1 = 1;
		sa2 = tc.lda;
		off = 0;
	} else if ( layout === 'row' ) {
		sa1 = N;
		sa2 = 1;
		off = 0;
	} else if ( layout === 'reversed' ) {
		sa1 = -N;
		sa2 = 1;
		off = ( N - 1 ) * N;
	} else {
		sa1 = 2;
		sa2 = ( 2 * N ) + 3;
		off = 1;
	}
	A = new Float64Array( 2 * ( off + 1 + ( Math.abs( sa1 ) * N ) + ( Math.abs( sa2 ) * N ) ) ).fill( NaN );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			if ( ( tc.uplo === 'U' ) ? ( i <= j ) : ( i >= j ) ) {
				p = 2 * ( off + ( i * sa1 ) + ( j * sa2 ) );
				q = 2 * ( i + ( j * tc.lda ) );
				A[ p ] = inp.A[ q ];
				A[ p + 1 ] = inp.A[ q + 1 ];
			}
		}
	}
	zhemv( UPLO[ tc.uplo ], N, new Complex128( fromHex( tc.alpha[ 0 ] ), fromHex( tc.alpha[ 1 ] ) ), new Complex128Array( A.buffer ), sa1, sa2, off, new Complex128Array( x.buffer ), tc.incx, ( PAD / 2 ) + ( ( tc.incx < 0 ) ? ( N - 1 ) * -tc.incx : 0 ), new Complex128( fromHex( tc.beta[ 0 ] ), fromHex( tc.beta[ 1 ] ) ), new Complex128Array( y.buffer ), tc.incy, ( PAD / 2 ) + ( ( tc.incy < 0 ) ? ( N - 1 ) * -tc.incy : 0 ) ); // eslint-disable-line max-len
	for ( i = 0; i < PAD; i++ ) {
		assert.strictEqual( y[ i ], SENTINEL, tc.name + ' ' + layout + ': y padding before' );
		assert.strictEqual( y[ y.length - 1 - i ], SENTINEL, tc.name + ' ' + layout + ': y padding after' );
	}
	return y.subarray( PAD, y.length - PAD );
}

/**
* Asserts that a reference-order fixture gives gfortran's bits in every layout.
*
* @private
* @param {Array<Object>} cases - fixtures
*/
function checkLayouts( cases ) {
	let tc, k;
	for ( k = 0; k < cases.length; k++ ) {
		tc = cases[ k ];
		assertReference( runReference( tc, 'col' ), tc.y, tc.name + ' column-major' );
		assertReference( runReference( tc, 'row' ), tc.y, tc.name + ' row-major' );
		assertReference( runReference( tc, 'reversed' ), tc.y, tc.name + ' row-major, rows reversed' );
		assertReference( runReference( tc, 'general' ), tc.y, tc.name + ' general strides' );
	}
}

test( 'zhemv: upper matches reference BLAS bit for bit in every layout', function t() {
	checkLayouts( [ reforder_u_1, reforder_u_3, reforder_u_4, reforder_u_7, reforder_u_10_neg, reforder_u_13_neg, reforder_u_17, reforder_u_34 ] ); // eslint-disable-line max-len
});

test( 'zhemv: lower matches reference BLAS bit for bit in every layout', function t() {
	checkLayouts( [ reforder_l_1, reforder_l_3, reforder_l_4, reforder_l_7, reforder_l_10_neg, reforder_l_13_neg, reforder_l_17, reforder_l_34 ] ); // eslint-disable-line max-len
});


// Diagonal update order (ticket 0161): Y(J) = Y(J) + TEMP1*DBLE(A(J,J)) + ALPHA*TEMP2 is (Y(J) + TEMP1*DBLE(A(J,J))) + ALPHA*TEMP2.

/**
* Runs a Fortran `roundoff_*` case: A (lda = N), x and y formed from the fixture program's non-dyadic formulas.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {PositiveInteger} N - order of A
* @param {integer} incx - stride of x
* @param {integer} incy - stride of y
* @returns {Float64Array} output `y` (interleaved doubles)
*/
function runRoundoff( uplo, N, incx, incy ) {
	const nx = 1 + ( ( N - 1 ) * Math.abs( incx ) );
	const ny = 1 + ( ( N - 1 ) * Math.abs( incy ) );
	const A = new Float64Array( 2 * N * N );
	const x = new Float64Array( 2 * nx );
	const y = new Float64Array( 2 * ny );
	let k;
	for ( k = 1; k <= N * N; k++ ) {
		A[ ( 2 * k ) - 2 ] = ( ( ( k * 37 ) % 101 ) / 53.0 ) - 0.9;
		A[ ( 2 * k ) - 1 ] = 0.45 - ( ( ( k * 29 ) % 89 ) / 71.0 );
	}
	for ( k = 1; k <= nx; k++ ) {
		x[ ( 2 * k ) - 2 ] = ( ( ( k * 17 ) % 43 ) / 9.0 ) - 2.1;
		x[ ( 2 * k ) - 1 ] = ( ( ( k * 13 ) % 31 ) / 13.0 ) + 0.1;
	}
	for ( k = 1; k <= ny; k++ ) {
		y[ ( 2 * k ) - 2 ] = ( ( ( k * 7 ) % 19 ) / 3.0 ) - 2.0;
		y[ ( 2 * k ) - 1 ] = 1.0 - ( ( ( k * 11 ) % 23 ) / 17.0 );
	}
	zhemv( uplo, N, new Complex128( 0.7, -0.3 ), new Complex128Array( A.buffer ), 1, N, 0, new Complex128Array( x.buffer ), incx, ( incx < 0 ) ? ( N - 1 ) * -incx : 0, new Complex128( 1.1, 0.2 ), new Complex128Array( y.buffer ), incy, ( incy < 0 ) ? ( N - 1 ) * -incy : 0 ); // eslint-disable-line max-len
	return y;
}

test( 'zhemv: roundoff_u_33 (upper diagonal update, left to right)', function t() {
	assertReference( runRoundoff( 'upper', 33, 1, 1 ), roundoff_u_33.y, 'y' );
});

test( 'zhemv: roundoff_u_34_neg (upper diagonal update, left to right; non-unit strides)', function t() {
	assertReference( runRoundoff( 'upper', 34, -1, 2 ), roundoff_u_34_neg.y, 'y' );
});

test( 'zhemv: roundoff_l_33 (lower)', function t() {
	assertReference( runRoundoff( 'lower', 33, 1, 1 ), roundoff_l_33.y, 'y' );
});

test( 'zhemv: roundoff_l_34_neg (lower; non-unit strides)', function t() {
	assertReference( runRoundoff( 'lower', 34, 2, -1 ), roundoff_l_34_neg.y, 'y' );
});

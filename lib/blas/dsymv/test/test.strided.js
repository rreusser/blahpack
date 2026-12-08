/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { assertReference, fromHex } from '../../../../test/harness/exact.js';
import dsymv from './../lib/strided.js';
const strided = dsymv;

// FIXTURES //

import upper_basic from './fixtures/upper_basic.json' with { type: 'json' };
import lower_basic from './fixtures/lower_basic.json' with { type: 'json' };
import alpha_beta from './fixtures/alpha_beta.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import stride from './fixtures/stride.json' with { type: 'json' };
import lower_stride_alpha_beta from './fixtures/lower_stride_alpha_beta.json' with { type: 'json' };
import negative_stride from './fixtures/negative_stride.json' with { type: 'json' };
import reforder_u_7 from './fixtures/reforder_u_7.json' with { type: 'json' };
import reforder_l_7 from './fixtures/reforder_l_7.json' with { type: 'json' };
import reforder_u_12 from './fixtures/reforder_u_12.json' with { type: 'json' };
import reforder_l_12 from './fixtures/reforder_l_12.json' with { type: 'json' };
import reforder_u_9_neg from './fixtures/reforder_u_9_neg.json' with { type: 'json' };
import reforder_l_9_neg from './fixtures/reforder_l_9_neg.json' with { type: 'json' };
import reforder_u_1 from './fixtures/reforder_u_1.json' with { type: 'json' };
import reforder_l_6 from './fixtures/reforder_l_6.json' with { type: 'json' };
import reforder_u_130 from './fixtures/reforder_u_130.json' with { type: 'json' };
import reforder_l_130 from './fixtures/reforder_l_130.json' with { type: 'json' };
import reforder_u_517 from './fixtures/reforder_u_517.json' with { type: 'json' };
import reforder_l_517 from './fixtures/reforder_l_517.json' with { type: 'json' };
import reforder_u_1030_neg from './fixtures/reforder_u_1030_neg.json' with { type: 'json' };
import reforder_l_1030_neg from './fixtures/reforder_l_1030_neg.json' with { type: 'json' };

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

// TESTS //

test( 'dsymv: upper_basic (uplo=U, N=4, alpha=1, beta=0, unit strides)', function t() { // eslint-disable-line max-len
	const tc = upper_basic;

	// Symmetric matrix upper triangle stored in column-major:

	// Full: [[1,2,3,4],[2,5,6,7],[3,6,8,9],[4,7,9,10]]
	const A = new Float64Array([
		1,
		0,
		0,
		0,
		2,
		5,
		0,
		0,
		3,
		6,
		8,
		0,
		4,
		7,
		9,
		10
	]);
	const x = new Float64Array([ 1, 2, 3, 4 ]);
	const y = new Float64Array([ 0, 0, 0, 0 ]);

	dsymv( 'upper', 4, 1.0, A, 1, 4, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dsymv: lower_basic (uplo=L, N=4, alpha=1, beta=0, unit strides)', function t() { // eslint-disable-line max-len
	const tc = lower_basic;

	// Lower triangle stored in column-major:
	const A = new Float64Array([
		1,
		2,
		3,
		4,
		0,
		5,
		6,
		7,
		0,
		0,
		8,
		9,
		0,
		0,
		0,
		10
	]);
	const x = new Float64Array([ 1, 2, 3, 4 ]);
	const y = new Float64Array([ 0, 0, 0, 0 ]);

	dsymv( 'lower', 4, 1.0, A, 1, 4, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dsymv: alpha_beta (uplo=U, alpha=2, beta=0.5)', function t() {
	const tc = alpha_beta;
	const A = new Float64Array([
		1,
		0,
		0,
		0,
		2,
		5,
		0,
		0,
		3,
		6,
		8,
		0,
		4,
		7,
		9,
		10
	]);
	const x = new Float64Array([ 1, 2, 3, 4 ]);
	const y = new Float64Array([ 10, 20, 30, 40 ]);

	dsymv( 'upper', 4, 2.0, A, 1, 4, 0, x, 1, 0, 0.5, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dsymv: n_zero (quick return)', function t() {
	const tc = n_zero;
	const A = new Float64Array([ 1 ]);
	const x = new Float64Array([ 1 ]);
	const y = new Float64Array([ 99 ]);

	dsymv( 'upper', 0, 1.0, A, 1, 1, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dsymv: n_one (N=1, alpha=2, beta=3)', function t() {
	const tc = n_one;
	const A = new Float64Array([ 3 ]);
	const x = new Float64Array([ 5 ]);
	const y = new Float64Array([ 7 ]);

	// y = 2*3*5 + 3*7 = 30 + 21 = 51
	dsymv( 'upper', 1, 2.0, A, 1, 1, 0, x, 1, 0, 3.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dsymv: alpha_zero (alpha=0, just scales y by beta)', function t() {
	const tc = alpha_zero;
	const A = new Float64Array([ 1, 0, 0, 0, 2, 5, 0, 0, 3, 6, 8, 0, 4, 7, 9, 10 ]);
	const x = new Float64Array([ 1, 2, 3, 4 ]);
	const y = new Float64Array([ 10, 20, 30, 40 ]);

	dsymv( 'upper', 4, 0.0, A, 1, 4, 0, x, 1, 0, 2.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dsymv: stride (uplo=U, N=3, incx=2, incy=2)', function t() {
	const tc = stride;

	// Fortran upper triangle, LDA=3, N=3:

	// diagonal: A(1,1)=1, A(2,2)=2, A(3,3)=3, off-diags all 0

	// Column-major storage: [1,0,0, 0,2,0, 0,0,3]
	const A = new Float64Array([
		1,
		0,
		0,
		0,
		2,
		0,
		0,
		0,
		3
	]);
	const x = new Float64Array([ 1, 0, 2, 0, 3, 0 ]);
	const y = new Float64Array([ 1, 0, 2, 0, 3, 0 ]);

	dsymv( 'upper', 3, 1.0, A, 1, 3, 0, x, 2, 0, 1.0, y, 2, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dsymv: lower_stride_alpha_beta (uplo=L, N=3, incx=2, incy=2, alpha=2, beta=0.5)', function t() { // eslint-disable-line max-len
	const tc = lower_stride_alpha_beta;

	// Fortran lower triangle, LDA=3, N=3:

	// A(1,1)=1, A(2,1)=2, A(3,1)=3, A(2,2)=0, A(3,2)=4, A(3,3)=0

	// Symmetric: [[1,2,3],[2,0,4],[3,4,0]]

	// Column-major storage: [1,2,3, 0,0,4, 0,0,0]
	const A = new Float64Array([
		1,
		2,
		3,
		0,
		0,
		4,
		0,
		0,
		0
	]);
	const x = new Float64Array([ 1, 0, 2, 0, 3, 0 ]);
	const y = new Float64Array([ 10, 0, 20, 0, 30, 0 ]);

	dsymv( 'lower', 3, 2.0, A, 1, 3, 0, x, 2, 0, 0.5, y, 2, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dsymv: negative_stride (uplo=U, N=3, incx=-1, incy=-1)', function t() {
	const tc = negative_stride;

	// Upper triangle: [[1,2,3],[2,4,5],[3,5,6]]
	const A = new Float64Array([
		1,
		0,
		0,
		2,
		4,
		0,
		3,
		5,
		6
	]);
	const x = new Float64Array([ 1, 2, 3 ]);
	const y = new Float64Array([ 0, 0, 0 ]);

	// With incx=-1, Fortran KX = 1-(N-1)*(-1) = 3 → 0-based: offsetX = 2, strideX = -1 // eslint-disable-line max-len
	dsymv( 'upper', 3, 1.0, A, 1, 3, 0, x, -1, 2, 0.0, y, -1, 2 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dsymv: returns y', function t() {

	const A = new Float64Array([ 1 ]);
	const x = new Float64Array([ 1 ]);
	const y = new Float64Array([ 0 ]);
	const result = dsymv( 'upper', 1, 1.0, A, 1, 1, 0, x, 1, 0, 0.0, y, 1, 0 );
	assert.equal( result, y );
});

test( 'dsymv: alpha=0 and beta=1 quick return does not modify y', function t() {
	const A = new Float64Array([ 1, 2, 2, 3 ]);
	const x = new Float64Array([ 1, 2 ]);
	const y = new Float64Array([ 99, 88 ]);

	dsymv( 'upper', 2, 0.0, A, 1, 2, 0, x, 1, 0, 1.0, y, 1, 0 );
	assert.equal( y[ 0 ], 99 );
	assert.equal( y[ 1 ], 88 );
});

// strided validation tests

test( 'dsymv: strided throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		strided( 'invalid', 2, 1.0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 2 ), 1, 0, 0.0, new Float64Array( 2 ), 1, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'dsymv: strided throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		strided( 'upper', -1, 1.0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 2 ), 1, 0, 0.0, new Float64Array( 2 ), 1, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'dsymv: strided throws RangeError for zero strideX', function t() {
	assert.throws( function throws() {
		strided( 'upper', 2, 1.0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 2 ), 0, 0, 0.0, new Float64Array( 2 ), 1, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'dsymv: strided throws RangeError for zero strideY', function t() {
	assert.throws( function throws() {
		strided( 'upper', 2, 1.0, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 2 ), 1, 0, 0.0, new Float64Array( 2 ), 0, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

// The column walk has a four-wide main pass (rectangular sweep + 4x4
// diagonal corner) and a scalar remainder for both uplo values; N = 9
// exercises all of them, in both storage orders.

/**
* Computes reference symv with plain loops, reading only the stored triangle.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of A
* @param {number} alpha - scalar
* @param {Float64Array} A - matrix (stored triangle)
* @param {integer} sa1 - stride of first dimension
* @param {integer} sa2 - stride of second dimension
* @param {Float64Array} x - input vector
* @param {number} beta - scalar
* @param {Float64Array} y - output vector (mutated)
* @returns {Float64Array} `y`
*/
function naiveSymv( uplo, N, alpha, A, sa1, sa2, x, beta, y ) {
	let sum, lo, hi, i, j;
	for ( i = 0; i < N; i++ ) {
		sum = 0.0;
		for ( j = 0; j < N; j++ ) {
			lo = Math.min( i, j );
			hi = Math.max( i, j );
			if ( uplo === 'upper' ) {
				sum += A[ ( lo * sa1 ) + ( hi * sa2 ) ] * x[ j ];
			} else {
				sum += A[ ( hi * sa1 ) + ( lo * sa2 ) ] * x[ j ];
			}
		}
		y[ i ] = ( alpha * sum ) + ( beta * y[ i ] );
	}
	return y;
}

test( 'dsymv: blocked main pass + corner + remainder (N=9, both uplo, both layouts)', function t() {
	let expected, uplo, yref, act, sa1, sa2, A9, x9, y9, tc, i;
	const cases = [
		[ 'upper', 1, 9, 'col' ],
		[ 'upper', 9, 1, 'row' ],
		[ 'lower', 1, 9, 'col' ],
		[ 'lower', 9, 1, 'row' ]
	];
	for ( tc = 0; tc < cases.length; tc++ ) {
		uplo = cases[ tc ][ 0 ];
		sa1 = cases[ tc ][ 1 ];
		sa2 = cases[ tc ][ 2 ];
		A9 = new Float64Array( 81 );
		for ( i = 0; i < 81; i++ ) {
			A9[ i ] = Math.sin( i + 1.0 );
		}
		x9 = new Float64Array( 9 );
		for ( i = 0; i < 9; i++ ) {
			x9[ i ] = Math.cos( i + 0.5 );
		}
		y9 = new Float64Array( 9 );
		for ( i = 0; i < 9; i++ ) {
			y9[ i ] = 1.0 / ( i + 2.0 );
		}
		yref = new Float64Array( y9 );
		expected = naiveSymv( uplo, 9, 0.7, A9, sa1, sa2, x9, 0.3, yref );
		act = strided( uplo, 9, 0.7, A9, sa1, sa2, 0, x9, 1, 0, 0.3, y9, 1, 0 ); // eslint-disable-line max-len
		assertArrayClose( act, expected, 1.0e-12, 'case ' + tc + ' (' + uplo + ', ' + cases[ tc ][ 3 ] + ')' );
	}
});

// Reference order (ticket 0133): every layout of the same logical matrix gives gfortran's bits.

/**
* Fills an array like the Fortran fixture program's `fill`: magnitudes 2^-12..2^12 mixed with near-cancelling +-(1 + k*2^-30).
*
* @private
* @param {NonNegativeInteger} n - number of values
* @param {Object} st - generator state (`st.seed` is updated)
* @returns {Array<number>} values
*/
function fill( n, st ) {
	let s, u, k;
	const out = [];
	for ( k = 1; k <= n; k++ ) {
		s = ( st.seed * 16807 ) % 2147483647;
		st.seed = s;
		u = s / 2147483647.0;
		switch ( Math.floor( s / 3 ) % 4 ) {
		case 0:
			out.push( ( u - 0.5 ) * Math.pow( 2.0, ( Math.floor( s / 7 ) % 25 ) - 12 ) );
			break;
		case 1:
			out.push( 1.0 + ( ( s % 97 ) * Math.pow( 2.0, -30 ) ) );
			break;
		case 2:
			out.push( -( 1.0 + ( ( s % 89 ) * Math.pow( 2.0, -30 ) ) ) );
			break;
		default:
			out.push( u - 0.5 );
		}
	}
	return out;
}

/**
* Returns a reference-order fixture's inputs, regenerated from its seed (and checked against the printed inputs when those are present).
*
* @private
* @param {Object} tc - fixture
* @returns {Object} inputs `A` (column-major, leading dimension `tc.lda`), `x` and `y0`
*/
function inputs( tc ) {
	const st = {
		'seed': tc.seed
	};
	const out = {
		'A': fill( tc.lda * tc.N, st ),
		'x': fill( 1 + ( ( tc.N - 1 ) * Math.abs( tc.incx ) ), st ),
		'y0': fill( 1 + ( ( tc.N - 1 ) * Math.abs( tc.incy ) ), st )
	};
	if ( tc.A !== void 0 ) {
		assertReference( out.A, tc.A, tc.name + ': regenerated A' );
		assertReference( out.x, tc.x, tc.name + ': regenerated x' );
		assertReference( out.y0, tc.y0, tc.name + ': regenerated y0' );
	}
	return out;
}

/**
* Runs a reference-order fixture with the stored triangle of A in a given layout (every other element of A is NaN). `x` and `y` sit inside padding filled with a sentinel, and the padding of `y` must come back unchanged.
*
* @private
* @param {Object} tc - fixture
* @param {string} layout - `'col'`, `'row'`, `'general'` or `'negrow'`
* @returns {Float64Array} output `y` storage
*/
function runReference( tc, layout ) {
	let off, sa1, sa2, A, i, j;
	const PAD = 8;
	const SENTINEL = 7.0;
	const N = tc.N;
	const uplo = ( tc.uplo === 'U' ) ? 'upper' : 'lower';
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
	} else if ( layout === 'general' ) {
		sa1 = 2;
		sa2 = ( 2 * N ) + 3;
		off = 1;
	} else {
		sa1 = N + 1;
		sa2 = -1;
		off = N - 1;
	}
	A = new Float64Array( off + ( Math.abs( sa1 ) * N ) + ( Math.abs( sa2 ) * N ) ).fill( NaN );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			if ( ( uplo === 'upper' && i <= j ) || ( uplo === 'lower' && i >= j ) ) {
				A[ off + ( i * sa1 ) + ( j * sa2 ) ] = inp.A[ i + ( j * tc.lda ) ];
			}
		}
	}
	strided( uplo, N, fromHex( tc.alpha[ 0 ] ), A, sa1, sa2, off, x, tc.incx, PAD + ( ( tc.incx < 0 ) ? ( N - 1 ) * -tc.incx : 0 ), fromHex( tc.beta[ 0 ] ), y, tc.incy, PAD + ( ( tc.incy < 0 ) ? ( N - 1 ) * -tc.incy : 0 ) ); // eslint-disable-line max-len
	for ( i = 0; i < PAD; i++ ) {
		assert.strictEqual( y[ i ], SENTINEL, tc.name + ' ' + layout + ': y padding before' );
		assert.strictEqual( y[ y.length - 1 - i ], SENTINEL, tc.name + ' ' + layout + ': y padding after' );
	}
	return y.subarray( PAD, y.length - PAD );
}

/**
* Asserts that reference-order fixtures give the reference's bits in column-major, row-major, general-stride and negative-stride layouts.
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
		assertReference( runReference( tc, 'general' ), tc.y, tc.name + ' general strides' );
		assertReference( runReference( tc, 'negrow' ), tc.y, tc.name + ' row-major, negative column stride' );
	}
}

test( 'dsymv: upper matches reference BLAS bit for bit in every layout (column walk)', function t() {
	checkLayouts( [ reforder_u_7, reforder_u_12, reforder_u_9_neg, reforder_u_1 ] );
});

test( 'dsymv: lower matches reference BLAS bit for bit in every layout (column walk)', function t() {
	checkLayouts( [ reforder_l_7, reforder_l_12, reforder_l_9_neg, reforder_l_6 ] );
});

test( 'dsymv: upper matches reference BLAS bit for bit in every layout (row walk, strip boundaries)', function t() {
	checkLayouts( [ reforder_u_130, reforder_u_517, reforder_u_1030_neg ] );
});

test( 'dsymv: lower matches reference BLAS bit for bit in every layout (row walk, strip boundaries)', function t() {
	checkLayouts( [ reforder_l_130, reforder_l_517, reforder_l_1030_neg ] );
});

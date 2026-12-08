/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { assertReference, fromHex } from '../../../../test/harness/exact.js';
import dgemv from './../lib/strided.js';
const strided = dgemv;

// FIXTURES //

import basic from './fixtures/basic.json' with { type: 'json' };
import transpose from './fixtures/transpose.json' with { type: 'json' };
import alpha_beta from './fixtures/alpha_beta.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import m_zero from './fixtures/m_zero.json' with { type: 'json' };
import stride from './fixtures/stride.json' with { type: 'json' };
import transpose_alpha_beta from './fixtures/transpose_alpha_beta.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import reforder_n_7x7 from './fixtures/reforder_n_7x7.json' with { type: 'json' };
import reforder_n_17x10 from './fixtures/reforder_n_17x10.json' with { type: 'json' };
import reforder_n_9x13_neg from './fixtures/reforder_n_9x13_neg.json' with { type: 'json' };
import reforder_n_5x1 from './fixtures/reforder_n_5x1.json' with { type: 'json' };
import reforder_n_1x6 from './fixtures/reforder_n_1x6.json' with { type: 'json' };
import reforder_t_7x9 from './fixtures/reforder_t_7x9.json' with { type: 'json' };
import reforder_t_10x17 from './fixtures/reforder_t_10x17.json' with { type: 'json' };
import reforder_t_13x6_neg from './fixtures/reforder_t_13x6_neg.json' with { type: 'json' };
import reforder_t_8x5 from './fixtures/reforder_t_8x5.json' with { type: 'json' };
import reforder_t_9x1 from './fixtures/reforder_t_9x1.json' with { type: 'json' };
import reforder_t_70x67 from './fixtures/reforder_t_70x67.json' with { type: 'json' };
import reforder_t_5x4099 from './fixtures/reforder_t_5x4099.json' with { type: 'json' };
import reforder_t_overflow from './fixtures/reforder_t_overflow.json' with { type: 'json' };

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

// A = [1 4; 2 5; 3 6] column-major (3x2): strideA1=1, strideA2=3
const A = new Float64Array( [ 1, 2, 3, 4, 5, 6 ] );

test( 'dgemv: basic trans=N', function t() {
	const tc = basic;
	const x = new Float64Array( [ 1, 2 ] );
	const y = new Float64Array( 3 );
	dgemv( 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'basic' );
});

test( 'dgemv: transpose trans=T', function t() {
	const tc = transpose;
	const x = new Float64Array( [ 1, 2, 3 ] );
	const y = new Float64Array( 2 );
	dgemv( 'transpose', 3, 2, 1.0, A, 1, 3, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'transpose' );
});

test( 'dgemv: alpha and beta scaling', function t() {
	const tc = alpha_beta;
	const x = new Float64Array( [ 1, 2 ] );
	const y = new Float64Array( [ 10, 20, 30 ] );
	dgemv( 'no-transpose', 3, 2, 2.0, A, 1, 3, 0, x, 1, 0, 3.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'alpha_beta' );
});

test( 'dgemv: N=0 quick return', function t() {
	const tc = n_zero;
	const y = new Float64Array( [ 99 ] );
	dgemv( 'no-transpose', 3, 0, 1.0, A, 1, 3, 0, new Float64Array( 2 ), 1, 0, 0.0, y, 1, 0 ); // eslint-disable-line max-len
	assertArrayClose( y, tc.y, 1e-14, 'n_zero' );
});

test( 'dgemv: M=0 quick return', function t() {
	const tc = m_zero;
	const y = new Float64Array( [ 99 ] );
	dgemv( 'no-transpose', 0, 2, 1.0, A, 1, 1, 0, new Float64Array( 2 ), 1, 0, 0.0, y, 1, 0 ); // eslint-disable-line max-len
	assertArrayClose( y, tc.y, 1e-14, 'm_zero' );
});

test( 'dgemv: non-unit strides incx=2, incy=2', function t() {

	const tc = stride;
	const x = new Float64Array( 20 );
	x[ 0 ] = 1;
	x[ 2 ] = 2;
	const y = new Float64Array( 20 );
	y[ 0 ] = 10;
	y[ 2 ] = 20;
	y[ 4 ] = 30;
	dgemv( 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, x, 2, 0, 1.0, y, 2, 0 );
	assertArrayClose( y.subarray( 0, 6 ), tc.y, 1e-14, 'stride' );
});

test( 'dgemv: transpose with alpha and beta', function t() {
	const tc = transpose_alpha_beta;
	const x = new Float64Array( [ 1, 1, 1 ] );
	const y = new Float64Array( [ 5, 10 ] );
	dgemv( 'transpose', 3, 2, 2.0, A, 1, 3, 0, x, 1, 0, 3.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'transpose_alpha_beta' );
});

test( 'dgemv: alpha=0 just scales y by beta', function t() {
	const tc = alpha_zero;
	const y = new Float64Array( [ 10, 20, 30 ] );
	dgemv( 'no-transpose', 3, 2, 0.0, A, 1, 3, 0, new Float64Array( 2 ), 1, 0, 2.0, y, 1, 0 ); // eslint-disable-line max-len
	assertArrayClose( y, tc.y, 1e-14, 'alpha_zero' );
});

// strided validation tests

test( 'dgemv: strided throws TypeError for invalid trans', function t() {
	assert.throws( function throws() {
		strided( 'invalid', 2, 2, 1.0, A, 1, 3, 0, new Float64Array( 2 ), 1, 0, 0.0, new Float64Array( 3 ), 1, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'dgemv: strided throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		strided( 'no-transpose', -1, 2, 1.0, A, 1, 3, 0, new Float64Array( 2 ), 1, 0, 0.0, new Float64Array( 3 ), 1, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'dgemv: strided throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		strided( 'no-transpose', 2, -1, 1.0, A, 1, 3, 0, new Float64Array( 2 ), 1, 0, 0.0, new Float64Array( 3 ), 1, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'dgemv: strided throws RangeError for zero strideX', function t() {
	assert.throws( function throws() {
		strided( 'no-transpose', 2, 2, 1.0, A, 1, 3, 0, new Float64Array( 2 ), 0, 0, 0.0, new Float64Array( 3 ), 1, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'dgemv: strided throws RangeError for zero strideY', function t() {
	assert.throws( function throws() {
		strided( 'no-transpose', 2, 2, 1.0, A, 1, 3, 0, new Float64Array( 2 ), 1, 0, 0.0, new Float64Array( 3 ), 0, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

// The blocked kernel has separate four-wide main loops and scalar remainder
// loops in both dot and axpy form; sizes >= 8 with remainders exercise all
// four, in both storage orders.

/**
* Computes reference gemv with plain loops.
*
* @private
* @param {string} trans - transpose mode
* @param {NonNegativeInteger} M - rows of A
* @param {NonNegativeInteger} N - columns of A
* @param {number} alpha - scalar
* @param {Float64Array} A - matrix
* @param {integer} sa1 - stride of first dimension
* @param {integer} sa2 - stride of second dimension
* @param {Float64Array} x - input vector
* @param {number} beta - scalar
* @param {Float64Array} y - output vector (mutated)
* @returns {Float64Array} `y`
*/
function naiveGemv( trans, M, N, alpha, A, sa1, sa2, x, beta, y ) {
	let sum, i, j;
	const leny = ( trans === 'no-transpose' ) ? M : N;
	const lenx = ( trans === 'no-transpose' ) ? N : M;
	for ( i = 0; i < leny; i++ ) {
		sum = 0.0;
		for ( j = 0; j < lenx; j++ ) {
			if ( trans === 'no-transpose' ) {
				sum += A[ ( i * sa1 ) + ( j * sa2 ) ] * x[ j ];
			} else {
				sum += A[ ( j * sa1 ) + ( i * sa2 ) ] * x[ j ];
			}
		}
		y[ i ] = ( alpha * sum ) + ( beta * y[ i ] );
	}
	return y;
}

test( 'dgemv: blocked main loops + remainders (9x7, both trans, both layouts)', function t() {
	let expected, trans, yref, lenx, leny, act, sa1, sa2, A9, x9, y9, tc, i;
	const cases = [
		[ 'no-transpose', 1, 9, 'col' ],
		[ 'transpose', 1, 9, 'col' ],
		[ 'no-transpose', 7, 1, 'row' ],
		[ 'transpose', 7, 1, 'row' ]
	];
	for ( tc = 0; tc < cases.length; tc++ ) {
		trans = cases[ tc ][ 0 ];
		sa1 = cases[ tc ][ 1 ];
		sa2 = cases[ tc ][ 2 ];
		lenx = ( trans === 'no-transpose' ) ? 7 : 9;
		leny = ( trans === 'no-transpose' ) ? 9 : 7;
		A9 = new Float64Array( 63 );
		for ( i = 0; i < 63; i++ ) {
			A9[ i ] = Math.sin( i + 1.0 );
		}
		x9 = new Float64Array( lenx );
		for ( i = 0; i < lenx; i++ ) {
			x9[ i ] = Math.cos( i + 0.5 );
		}
		y9 = new Float64Array( leny );
		for ( i = 0; i < leny; i++ ) {
			y9[ i ] = 1.0 / ( i + 2.0 );
		}
		yref = new Float64Array( y9 );
		expected = naiveGemv( trans, 9, 7, 0.7, A9, sa1, sa2, x9, 0.3, yref );
		act = strided( trans, 9, 7, 0.7, A9, sa1, sa2, 0, x9, 1, 0, 0.3, y9, 1, 0 ); // eslint-disable-line max-len
		assertArrayClose( act, expected, 1.0e-12, 'case ' + tc + ' (' + trans + ', ' + cases[ tc ][ 3 ] + ')' );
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
* Returns a reference-order fixture's inputs: regenerated from its seed when it has one (and checked against the printed inputs when those are present), else the printed inputs.
*
* @private
* @param {Object} tc - fixture
* @returns {Object} inputs `A`, `x`, `y0` and the lengths `lenx`, `leny`
*/
function inputs( tc ) {
	let out;
	const lenx = ( tc.trans === 'N' ) ? tc.N : tc.M;
	const leny = ( tc.trans === 'N' ) ? tc.M : tc.N;
	const st = {
		'seed': tc.seed
	};
	if ( tc.seed === void 0 ) {
		return {
			'A': tc.A.map( fromHex ),
			'x': tc.x.map( fromHex ),
			'y0': tc.y0.map( fromHex ),
			'lenx': lenx,
			'leny': leny
		};
	}
	out = {
		'A': fill( tc.lda * tc.N, st ),
		'x': fill( 1 + ( ( lenx - 1 ) * Math.abs( tc.incx ) ), st ),
		'y0': fill( 1 + ( ( leny - 1 ) * Math.abs( tc.incy ) ), st ),
		'lenx': lenx,
		'leny': leny
	};
	if ( tc.A !== void 0 ) {
		assertReference( out.A, tc.A, tc.name + ': regenerated A' );
		assertReference( out.x, tc.x, tc.name + ': regenerated x' );
		assertReference( out.y0, tc.y0, tc.name + ': regenerated y0' );
	}
	return out;
}

/**
* Runs a reference-order fixture with A stored in a given layout. `x` and `y` sit inside padding filled with a sentinel, and the padding of `y` must come back unchanged.
*
* @private
* @param {Object} tc - fixture
* @param {string} layout - `'col'`, `'row'` or `'general'`
* @returns {Float64Array} output `y` storage
*/
function runReference( tc, layout ) {
	let off, sa1, sa2, A, i, j;
	const PAD = 8;
	const SENTINEL = 7.0;
	const inp = inputs( tc );
	const trans = ( tc.trans === 'N' ) ? 'no-transpose' : 'transpose';
	const x = new Float64Array( inp.x.length + ( 2 * PAD ) ).fill( SENTINEL );
	const y = new Float64Array( inp.y0.length + ( 2 * PAD ) ).fill( SENTINEL );
	x.set( inp.x, PAD );
	y.set( inp.y0, PAD );
	if ( layout === 'col' ) {
		A = new Float64Array( inp.A );
		sa1 = 1;
		sa2 = tc.lda;
		off = 0;
	} else {
		if ( layout === 'row' ) {
			sa1 = tc.N;
			sa2 = 1;
			off = 0;
		} else {
			sa1 = 2;
			sa2 = ( 2 * tc.M ) + 3;
			off = 1;
		}
		A = new Float64Array( off + ( Math.abs( sa1 ) * tc.M ) + ( Math.abs( sa2 ) * tc.N ) ).fill( NaN );
		for ( j = 0; j < tc.N; j++ ) {
			for ( i = 0; i < tc.M; i++ ) {
				A[ off + ( i * sa1 ) + ( j * sa2 ) ] = inp.A[ i + ( j * tc.lda ) ];
			}
		}
	}
	strided( trans, tc.M, tc.N, fromHex( tc.alpha[ 0 ] ), A, sa1, sa2, off, x, tc.incx, PAD + ( ( tc.incx < 0 ) ? ( inp.lenx - 1 ) * -tc.incx : 0 ), fromHex( tc.beta[ 0 ] ), y, tc.incy, PAD + ( ( tc.incy < 0 ) ? ( inp.leny - 1 ) * -tc.incy : 0 ) ); // eslint-disable-line max-len
	for ( i = 0; i < PAD; i++ ) {
		assert.strictEqual( y[ i ], SENTINEL, tc.name + ' ' + layout + ': y padding before' );
		assert.strictEqual( y[ y.length - 1 - i ], SENTINEL, tc.name + ' ' + layout + ': y padding after' );
	}
	return y.subarray( PAD, y.length - PAD );
}

/**
* Asserts that reference-order fixtures give the reference's bits in column-major, row-major and general-stride layouts.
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
	}
}

test( 'dgemv: no-transpose matches reference BLAS bit for bit in every layout', function t() {
	checkLayouts( [ reforder_n_7x7, reforder_n_17x10, reforder_n_9x13_neg, reforder_n_5x1, reforder_n_1x6 ] ); // eslint-disable-line max-len
});

test( 'dgemv: transpose matches reference BLAS bit for bit in every layout (strided dot form, strip form, strip boundary, cancellation before overflow)', function t() {
	checkLayouts( [ reforder_t_7x9, reforder_t_10x17, reforder_t_13x6_neg, reforder_t_8x5, reforder_t_9x1, reforder_t_70x67, reforder_t_5x4099, reforder_t_overflow ] ); // eslint-disable-line max-len
});

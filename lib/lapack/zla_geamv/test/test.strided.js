/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-len, camelcase, max-lines */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zla_geamv from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'zla_geamv.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( parseLine );

/**
* Parses a JSON line.
*
* @private
* @param {string} line - JSON line
* @returns {Object} parsed object
*/
function parseLine( line ) {
	return JSON.parse( line );
}


// FUNCTIONS //

/**
* Locates a named fixture case.
*
* @private
* @param {string} name - case name
* @returns {Object} case
*/
function findCase( name ) {
	let i;
	for ( i = 0; i < fixture.length; i++ ) {
		if ( fixture[ i ].name === name ) {
			return fixture[ i ];
		}
	}
	return null;
}

/**
* Asserts that two scalars are close.
*
* @private
* @param {number} actual - computed value
* @param {number} expected - expected value
* @param {number} tol - relative tolerance
* @param {string} msg - failure message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts that two arrays are element-wise close.
*
* @private
* @param {Float64Array} actual - computed values
* @param {Array} expected - expected values
* @param {number} tol - relative tolerance
* @param {string} msg - failure message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length >= expected.length, true, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}


// TESTS //

test( 'zla_geamv: notrans_basic (3x3, alpha=1.5, beta=0.5)', function t() {
	const tc = findCase( 'notrans_basic' );
	const A = new Complex128Array( tc.A );
	const x = new Complex128Array( tc.x );
	const y = new Float64Array([
		1.0,
		-2.0,
		3.0
	]);
	zla_geamv( 'no-transpose', 3, 3, 1.5, A, 1, 3, 0, x, 1, 0, 0.5, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'zla_geamv: trans_basic (3x3, alpha=1, beta=1)', function t() {
	const tc = findCase( 'trans_basic' );
	const A = new Complex128Array( tc.A );
	const x = new Complex128Array( tc.x );
	const y = new Float64Array([
		1.0,
		-2.0,
		3.0
	]);
	zla_geamv( 'transpose', 3, 3, 1.0, A, 1, 3, 0, x, 1, 0, 1.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'zla_geamv: conjtrans_basic (3x3, alpha=2, beta=0)', function t() {
	const tc = findCase( 'conjtrans_basic' );
	const A = new Complex128Array( tc.A );
	const x = new Complex128Array( tc.x );
	const y = new Float64Array([
		0.0,
		0.0,
		0.0
	]);
	zla_geamv( 'conjugate-transpose', 3, 3, 2.0, A, 1, 3, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'zla_geamv: beta_zero (clears y regardless of input)', function t() {
	const tc = findCase( 'beta_zero' );
	const A = new Complex128Array([
		1.0,
		0.0,
		2.0,
		0.0,
		3.0,
		0.0,
		4.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		0.0,
		1.0,
		0.0
	]);
	const y = new Float64Array([
		99.0,
		99.0
	]);
	zla_geamv( 'no-transpose', 2, 2, 1.0, A, 1, 2, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'zla_geamv: beta_one_alpha_zero (quick return)', function t() {
	const tc = findCase( 'beta_one_alpha_zero' );
	const A = new Complex128Array([
		1.0,
		0.0,
		2.0,
		0.0,
		3.0,
		0.0,
		4.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		0.0,
		1.0,
		0.0
	]);
	const y = new Float64Array([
		7.0,
		-3.0
	]);
	zla_geamv( 'no-transpose', 2, 2, 0.0, A, 1, 2, 0, x, 1, 0, 1.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'zla_geamv: alpha_two_beta_half', function t() {
	const tc = findCase( 'alpha_two_beta_half' );

	// A column-major (2x2): col1 = (1,1),(2,-1); col2 = (0.5,0.5),(3,2)
	const A = new Complex128Array([
		1.0,
		1.0,
		2.0,
		-1.0,
		0.5,
		0.5,
		3.0,
		2.0
	]);
	const x = new Complex128Array([
		1.0,
		2.0,
		-1.0,
		1.0
	]);
	const y = new Float64Array([
		2.0,
		-4.0
	]);
	zla_geamv( 'no-transpose', 2, 2, 2.0, A, 1, 2, 0, x, 1, 0, 0.5, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'zla_geamv: neg_incx_incy (notrans, M=3, N=2, negative strides)', function t() {
	const tc = findCase( 'neg_incx_incy' );

	// A: 3 rows x 2 cols, LDA=3, real entries 1..6
	const A = new Complex128Array([
		1.0,
		0.0,
		2.0,
		0.0,
		3.0,
		0.0,
		4.0,
		0.0,
		5.0,
		0.0,
		6.0,
		0.0
	]);

	// x(1)=1, x(3)=2 with INCX=-2, LENX=N=2 in Fortran; JS offsetX=0 and base starts at kx = 0 - (lenx-1)*(strideX*2)
	const x = new Complex128Array([
		1.0,
		0.0,
		0.0,
		0.0,
		2.0,
		0.0,
		0.0,
		0.0
	]);

	// y has 6 slots, INCY=-2, LENY=M=3, offsetY=0, base starts at iy = 0 - 2*(-2) = 4
	const y = new Float64Array([
		0.1,
		0.0,
		0.2,
		0.0,
		0.3,
		0.0
	]);
	zla_geamv( 'no-transpose', 3, 2, 1.0, A, 1, 3, 0, x, -2, 0, 1.0, y, -2, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'zla_geamv: rect_mlt_n (M=2 < N=4, notrans)', function t() {
	const tc = findCase( 'rect_mlt_n' );
	const A = new Complex128Array([
		1.0,
		0.5,
		-1.0,
		2.0,
		2.0,
		-1.0,
		0.0,
		1.5,
		3.0,
		1.0,
		1.0,
		-2.0,
		-0.5,
		0.5,
		2.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		1.0,
		0.5,
		-0.5,
		-1.0,
		0.0,
		2.0,
		1.0
	]);
	const y = new Float64Array([
		1.0,
		2.0
	]);
	zla_geamv( 'no-transpose', 2, 4, 1.0, A, 1, 2, 0, x, 1, 0, 1.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'zla_geamv: rect_mgt_n (M=4 > N=2, trans)', function t() {
	const tc = findCase( 'rect_mgt_n' );
	const A = new Complex128Array([
		1.0,
		0.5,
		-1.0,
		2.0,
		0.0,
		0.0,
		2.5,
		-0.5,
		2.0,
		-1.0,
		0.0,
		1.5,
		1.0,
		1.0,
		-1.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		1.0,
		0.5,
		-0.5,
		-1.0,
		0.0,
		2.0,
		1.0
	]);
	const y = new Float64Array([
		0.0,
		0.0
	]);
	zla_geamv( 'transpose', 4, 2, 1.0, A, 1, 4, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'zla_geamv: n_zero (quick return)', function t() {
	const tc = findCase( 'n_zero' );
	const A = new Complex128Array([
		0.0,
		0.0,
		0.0,
		0.0
	]);
	const x = new Complex128Array([
		0.0,
		0.0
	]);
	const y = new Float64Array([
		5.0,
		6.0
	]);
	zla_geamv( 'no-transpose', 2, 0, 1.0, A, 1, 2, 0, x, 1, 0, 1.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'zla_geamv: m_zero (quick return)', function t() {
	const tc = findCase( 'm_zero' );
	const A = new Complex128Array([
		0.0,
		0.0,
		0.0,
		0.0
	]);
	const x = new Complex128Array([
		0.0,
		0.0,
		0.0,
		0.0
	]);
	const y = new Float64Array([
		5.0
	]);
	zla_geamv( 'no-transpose', 0, 2, 1.0, A, 1, 1, 0, x, 1, 0, 1.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

// Additional coverage tests

test( 'zla_geamv: symbolic zero row preserved', function t() {
	// Row 0 of A is all zero, starting y is zero => result y[0] is symbolic zero (no SAFE1 perturbation).
	const A = new Complex128Array([
		0.0,
		0.0,
		1.0,
		0.0,
		0.0,
		0.0,
		1.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		0.0,
		1.0,
		0.0
	]);
	const y = new Float64Array([
		0.0,
		0.0
	]);
	zla_geamv( 'no-transpose', 2, 2, 1.0, A, 1, 2, 0, x, 1, 0, 0.0, y, 1, 0 );
	assert.equal( y[ 0 ], 0.0, 'y[0] symbolic zero' );
	assertClose( y[ 1 ], 2.0, 1e-14, 'y[1]' );
});

test( 'zla_geamv: transpose symbolic zero column preserved', function t() {
	// Column 0 of A is zero => for trans, y[0] loops over A(:,0) which is all zero.
	const A = new Complex128Array([
		0.0,
		0.0,
		0.0,
		0.0,
		1.0,
		0.0,
		1.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		0.0,
		1.0,
		0.0
	]);
	const y = new Float64Array([
		0.0,
		0.0
	]);
	zla_geamv( 'transpose', 2, 2, 1.0, A, 1, 2, 0, x, 1, 0, 0.0, y, 1, 0 );
	assert.equal( y[ 0 ], 0.0, 'y[0] symbolic zero' );
	assertClose( y[ 1 ], 2.0, 1e-14, 'y[1]' );
});

test( 'zla_geamv: negative y with beta (unit strides, trans)', function t() {
	// Covers the y[iy] < 0 perturbation branch after beta*|y|.
	const A = new Complex128Array([
		1.0,
		0.0,
		0.0,
		1.0,
		0.0,
		1.0,
		1.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		0.0,
		0.0,
		1.0
	]);
	const y = new Float64Array([
		-2.0,
		3.0
	]);
	zla_geamv( 'transpose', 2, 2, 1.0, A, 1, 2, 0, x, 1, 0, 1.0, y, 1, 0 );

	// Col 0 of A = [(1,0),(0,1)], CABS1 = 1,1. y[0] = 1*|y[0]| + 1*1 + 1*1 = 4

	// Col 1 of A = [(0,1),(1,0)], CABS1 = 1,1. y[1] = 1*3 + 1 + 1 = 5
	assertClose( y[ 0 ], 4.0, 1e-12, 'y[0]' );
	assertClose( y[ 1 ], 5.0, 1e-12, 'y[1]' );
});

test( 'zla_geamv: alpha=0 beta=0.5 (notrans) scales |y| only', function t() {
	const A = new Complex128Array([
		1.0,
		0.0,
		2.0,
		0.0,
		3.0,
		0.0,
		4.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		0.0,
		1.0,
		0.0
	]);
	const y = new Float64Array([
		-4.0,
		6.0
	]);
	zla_geamv( 'no-transpose', 2, 2, 0.0, A, 1, 2, 0, x, 1, 0, 0.5, y, 1, 0 );

	// Since alpha=0, inner loop skipped; symbZero=false (y was nonzero), so SAFE1 added (absorbed).
	assertClose( y[ 0 ], 2.0, 1e-12, 'y[0]' );
	assertClose( y[ 1 ], 3.0, 1e-12, 'y[1]' );
});

test( 'zla_geamv: alpha=0 beta=0.5 (trans) scales |y| only', function t() {
	const A = new Complex128Array([
		1.0,
		0.0,
		2.0,
		0.0,
		3.0,
		0.0,
		4.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		0.0,
		1.0,
		0.0
	]);
	const y = new Float64Array([
		-4.0,
		6.0
	]);
	zla_geamv( 'transpose', 2, 2, 0.0, A, 1, 2, 0, x, 1, 0, 0.5, y, 1, 0 );
	assertClose( y[ 0 ], 2.0, 1e-12, 'y[0]' );
	assertClose( y[ 1 ], 3.0, 1e-12, 'y[1]' );
});

test( 'zla_geamv: y[iy] already zero with beta != 0 (notrans)', function t() {
	// Hits the "else if (y[iy] === 0.0)" branch where beta is nonzero but y is zero.
	const A = new Complex128Array([
		1.0,
		0.0,
		2.0,
		0.0,
		3.0,
		0.0,
		4.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		0.0,
		1.0,
		0.0
	]);
	const y = new Float64Array([
		0.0,
		0.0
	]);
	zla_geamv( 'no-transpose', 2, 2, 1.0, A, 1, 2, 0, x, 1, 0, 2.0, y, 1, 0 );

	// y[0] = 1+3 = 4, y[1] = 2+4 = 6
	assertClose( y[ 0 ], 4.0, 1e-12, 'y[0]' );
	assertClose( y[ 1 ], 6.0, 1e-12, 'y[1]' );
});

test( 'zla_geamv: y[iy] already zero with beta != 0 (trans)', function t() {
	const A = new Complex128Array([
		1.0,
		0.0,
		2.0,
		0.0,
		3.0,
		0.0,
		4.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		0.0,
		1.0,
		0.0
	]);
	const y = new Float64Array([
		0.0,
		0.0
	]);
	zla_geamv( 'transpose', 2, 2, 1.0, A, 1, 2, 0, x, 1, 0, 2.0, y, 1, 0 );
	assertClose( y[ 0 ], 3.0, 1e-12, 'y[0]' );
	assertClose( y[ 1 ], 7.0, 1e-12, 'y[1]' );
});

test( 'zla_geamv: conjugate-transpose matches transpose on real x,A', function t() {
	const y1 = new Float64Array([
		0.0,
		0.0
	]);
	const y2 = new Float64Array([
		0.0,
		0.0
	]);
	const A = new Complex128Array([
		1.0,
		0.0,
		2.0,
		0.0,
		3.0,
		0.0,
		4.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		0.0,
		1.0,
		0.0
	]);
	zla_geamv( 'transpose', 2, 2, 1.0, A, 1, 2, 0, x, 1, 0, 0.0, y1, 1, 0 );
	zla_geamv( 'conjugate-transpose', 2, 2, 1.0, A, 1, 2, 0, x, 1, 0, 0.0, y2, 1, 0 );
	assertArrayClose( y1, y2, 0, 'conj==trans' );
});

// SIGN( SAFE1, Y ) WITH Y = -0 (ticket 0153) //

// Cases `sign_zero_*` of the fixture print Y as hex bit patterns: Y( IY ) = -0 reaches Y( IY ) + SIGN( SAFE1, Y( IY ) ), so gfortran gives -SAFE1.
const SIGN_ZERO_CASES = readFileSync( new URL( '../../../../test/fixtures/zla_geamv.jsonl', import.meta.url ), 'utf8' ).trim().split( '\n' ).map( function parse( line ) {
	return JSON.parse( line );
}).filter( function hasBits( c ) {
	return c.bits !== void 0;
});

/**
* Returns the double whose IEEE 754 bit pattern is the given hex string.
*
* @private
* @param {string} hex - 16 hex digits
* @returns {number} value
*/
function fromHex( hex ) {
	const v = new DataView( new ArrayBuffer( 8 ) );
	v.setBigUint64( 0, BigInt( '0x' + hex ) );
	return v.getFloat64( 0 );
}

/**
* Runs the inputs of `test_zla_geamv.f90`'s `sign_zero_cases` and asserts `y` matches gfortran bit for bit: case `beta` underflows `beta*|y|` to -0 (`alpha = 0`, `beta < 0`), case `alpha` starts from `y = -0` and underflows `alpha*|x|*|A|` to -0 (`alpha < 0`).
*
* @private
* @param {string} op - operation
* @param {string} label - operation label in the case name
* @param {integer} strideX - stride of `x`
* @param {string} kase - `'beta'` or `'alpha'`
*/
function checkSignZeroCase( op, label, strideX, kase ) {
	const name = 'sign_zero_' + label + '_incx' + strideX + '_' + kase;
	const tc = SIGN_ZERO_CASES.find( function byName( c ) {
		return c.name === name;
	});
	const A = new Complex128Array( 4 );
	for ( let k = 0; k < 4; k++ ) {
		A.set( [ 1.0, 0.0 ], k );
	}
	const x = new Complex128Array( [ 1.0e-300, 0.0, 1.0e-300, 0.0, 1.0e-300, 0.0, 1.0e-300, 0.0 ] );
	let alpha;
	let beta;
	let y;
	if ( kase === 'beta' ) {
		alpha = 0.0;
		beta = -1.0e-200;
		y = new Float64Array( [ 1.0e-200, -1.0e-200 ] );
	} else {
		alpha = -1.0e-300;
		beta = 1.0;
		y = new Float64Array( [ -0.0, -0.0 ] );
	}
	zla_geamv( op, 2, 2, alpha, A, 1, 2, 0, x, strideX, 0, beta, y, 1, 0 );
	for ( let k = 0; k < 2; k++ ) {
		const expected = fromHex( tc.bits[ k ] );
		assert.ok( Object.is( y[ k ], expected ), name + ': y[' + k + ']: expected ' + expected + ', got ' + y[ k ] );
		assert.ok( expected < 0.0, name + ': y[' + k + '] is -SAFE1' );
	}
}

test( 'zla_geamv: y = -0 at SIGN( SAFE1, Y ) gives -SAFE1, as gfortran (both operations, strideX = 1 and 2)', function t() {
	const ops = [ 'no-transpose', 'transpose' ];
	const labels = [ 'n', 't' ];
	for ( let i = 0; i < 2; i++ ) {
		for ( let sx = 1; sx <= 2; sx++ ) {
			checkSignZeroCase( ops[ i ], labels[ i ], sx, 'beta' );
			checkSignZeroCase( ops[ i ], labels[ i ], sx, 'alpha' );
		}
	}
});

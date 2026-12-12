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
import zla_gbamv from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'zla_gbamv.jsonl' ), 'utf8' ).trim().split( '\n' );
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

test( 'zla_gbamv: notrans_basic (4x4 band KL=1 KU=2, alpha=1.5 beta=0.5)', function t() {
	const tc = findCase( 'notrans_basic' );
	const AB = new Complex128Array( tc.AB );
	const x = new Complex128Array( tc.x );
	const y = new Float64Array([
		1.0,
		-2.0,
		3.0,
		-0.5
	]);

	// Column-major band storage: strideAB1=1, strideAB2=LDAB=4
	zla_gbamv( 'no-transpose', 4, 4, 1, 2, 1.5, AB, 1, 4, 0, x, 1, 0, 0.5, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-12, 'y' );
});

test( 'zla_gbamv: trans_basic (4x4 band, alpha=1 beta=1)', function t() {
	const base = findCase( 'notrans_basic' );
	const tc = findCase( 'trans_basic' );
	const AB = new Complex128Array( base.AB );
	const x = new Complex128Array( base.x );
	const y = new Float64Array([
		1.0,
		-2.0,
		3.0,
		-0.5
	]);
	zla_gbamv( 'transpose', 4, 4, 1, 2, 1.0, AB, 1, 4, 0, x, 1, 0, 1.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-12, 'y' );
});

test( 'zla_gbamv: conjtrans_basic (4x4 band, alpha=2 beta=0)', function t() {
	const base = findCase( 'notrans_basic' );
	const tc = findCase( 'conjtrans_basic' );
	const AB = new Complex128Array( base.AB );
	const x = new Complex128Array( base.x );
	const y = new Float64Array([
		0.0,
		0.0,
		0.0,
		0.0
	]);
	zla_gbamv( 'conjugate-transpose', 4, 4, 1, 2, 2.0, AB, 1, 4, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-12, 'y' );
});

test( 'zla_gbamv: beta_zero (tri-diagonal, beta=0 wipes y)', function t() {
	const tc = findCase( 'beta_zero' );
	const AB = new Complex128Array([
		0.0,
		0.0,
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
		0.0,
		7.0,
		0.0,
		0.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		0.0,
		1.0,
		0.0,
		1.0,
		0.0
	]);
	const y = new Float64Array([
		99.0,
		99.0,
		99.0
	]);
	zla_gbamv( 'no-transpose', 3, 3, 1, 1, 1.0, AB, 1, 3, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-12, 'y' );
});

test( 'zla_gbamv: beta_one_alpha_zero (quick return path)', function t() {
	const tc = findCase( 'beta_one_alpha_zero' );
	const AB = new Complex128Array( 9 );
	const x = new Complex128Array([
		1.0,
		0.0,
		1.0,
		0.0,
		1.0,
		0.0
	]);
	const y = new Float64Array([
		7.0,
		-3.0,
		2.5
	]);
	zla_gbamv( 'no-transpose', 3, 3, 1, 1, 0.0, AB, 1, 3, 0, x, 1, 0, 1.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-12, 'y' );
});

test( 'zla_gbamv: alpha_beta_scale (complex values, alpha=2 beta=0.5)', function t() {
	const tc = findCase( 'alpha_beta_scale' );
	const AB = new Complex128Array([
		0.0,
		0.0,
		1.0,
		1.0,
		2.0,
		-1.0,
		0.5,
		0.5,
		3.0,
		2.0,
		1.0,
		0.0,
		-1.0,
		2.0,
		2.5,
		-0.5,
		0.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		2.0,
		-1.0,
		1.0,
		0.5,
		0.5
	]);
	const y = new Float64Array([
		2.0,
		-4.0,
		1.0
	]);
	zla_gbamv( 'no-transpose', 3, 3, 1, 1, 2.0, AB, 1, 3, 0, x, 1, 0, 0.5, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-12, 'y' );
});

// The reference's fixture `neg_incx_incy` ([10.6, 0, 13.2, 0, 6.3, 0]) resets JX = KX on every row, so its last row reads x from its first element (ticket 0005).
test( 'zla_gbamv: neg_incx_incy (INCX=-2, INCY=-2)', function t() {
	const AB = new Complex128Array([
		0.0,
		0.0,
		1.0,
		1.0,
		2.0,
		0.0,
		0.5,
		0.5,
		3.0,
		0.0,
		1.0,
		-1.0,
		-1.0,
		0.0,
		2.5,
		0.0,
		0.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		0.0,
		0.0,
		0.0,
		2.0,
		1.0,
		0.0,
		0.0,
		-1.0,
		0.5,
		0.0,
		0.0
	]);
	const y = new Float64Array([
		0.1,
		0.0,
		0.2,
		0.0,
		0.3,
		0.0
	]);
	// Offsets index the first element: logical x = [(-1,0.5), (2,1), (1,0)], logical y = [0.3, 0.2, 0.1].
	zla_gbamv( 'no-transpose', 3, 3, 1, 1, 1.0, AB, 1, 3, 0, x, -2, 4, 1.0, y, -2, 4 );

	// Logical y = |y| + abs1(A)*abs1(x) = [6.3, 13.2, 8.6], stored backwards at stride 2:
	assertArrayClose( y, [ 8.6, 0.0, 13.2, 0.0, 6.3, 0.0 ], 1e-12, 'y' );
});

test( 'zla_gbamv: rect_mlt_n (M=3, N=4, TRANS=N)', function t() {
	const tc = findCase( 'rect_mlt_n' );
	const AB = new Complex128Array([
		0.0,
		0.0,
		1.0,
		0.5,
		-1.0,
		2.0,
		2.0,
		-1.0,
		0.0,
		1.5,
		1.0,
		1.0,
		3.0,
		1.0,
		1.0,
		-2.0,
		0.0,
		0.0,
		-0.5,
		0.5,
		0.0,
		0.0,
		0.0,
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
		2.0,
		-1.0
	]);
	zla_gbamv( 'no-transpose', 3, 4, 1, 1, 1.0, AB, 1, 3, 0, x, 1, 0, 1.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-12, 'y' );
});

test( 'zla_gbamv: rect_mgt_n (M=4, N=3, TRANS=T)', function t() {
	const tc = findCase( 'rect_mgt_n' );
	const AB = new Complex128Array([
		0.0,
		0.0,
		1.0,
		0.5,
		-1.0,
		2.0,
		0.0,
		1.0,
		2.0,
		-1.0,
		0.0,
		1.5,
		1.0,
		1.0,
		-1.0,
		0.0,
		3.0,
		1.0,
		1.0,
		-2.0,
		-0.5,
		0.5,
		0.0,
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
		0.0,
		0.0
	]);
	zla_gbamv( 'transpose', 4, 3, 2, 1, 1.0, AB, 1, 4, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-12, 'y' );
});

test( 'zla_gbamv: kl_zero_ku_zero (diagonal-only)', function t() {
	const tc = findCase( 'kl_zero_ku_zero' );
	const AB = new Complex128Array([
		2.0,
		1.0,
		-1.0,
		3.0,
		0.5,
		-0.5
	]);
	const x = new Complex128Array([
		1.0,
		0.0,
		0.0,
		2.0,
		-1.0,
		1.0
	]);
	const y = new Float64Array([
		1.0,
		-1.0,
		0.5
	]);
	zla_gbamv( 'no-transpose', 3, 3, 0, 0, 1.0, AB, 1, 1, 0, x, 1, 0, 1.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-12, 'y' );
});

test( 'zla_gbamv: M=0 throws (reference requires 0 <= kl <= M-1)', function t() {
	const AB = new Complex128Array( 4 );
	const x = new Complex128Array( 2 );
	const y = new Float64Array([
		5.0,
		6.0
	]);
	assert.throws( function throws() {
		zla_gbamv( 'no-transpose', 0, 2, 0, 0, 1.0, AB, 1, 1, 0, x, 1, 0, 2.0, y, 1, 0 );
	}, RangeError );
});

test( 'zla_gbamv: N=0 throws (reference requires 0 <= ku <= N-1)', function t() {
	const AB = new Complex128Array( 4 );
	const x = new Complex128Array( 2 );
	const y = new Float64Array([
		5.0,
		6.0
	]);
	assert.throws( function throws() {
		zla_gbamv( 'no-transpose', 2, 0, 0, 0, 1.0, AB, 1, 1, 0, x, 1, 0, 2.0, y, 1, 0 );
	}, RangeError );
});

test( 'zla_gbamv: quick return alpha=0 beta=1', function t() {
	const AB = new Complex128Array( 4 );
	const x = new Complex128Array( 2 );
	const y = new Float64Array([
		5.0,
		6.0
	]);
	zla_gbamv( 'no-transpose', 2, 2, 0, 0, 0.0, AB, 1, 1, 0, x, 1, 0, 1.0, y, 1, 0 );
	assert.equal( y[ 0 ], 5.0 );
	assert.equal( y[ 1 ], 6.0 );
});

test( 'zla_gbamv: non-unit stride x + transpose reads x at element j (ticket 0005)', function t() {
	// Diagonal-only so the inner band loop runs once per row; the reference resets JX = KX on every row and so reads x[0] for each row ([2, 4, 6]).
	const AB = new Complex128Array([
		1.0,
		0.0,
		2.0,
		0.0,
		3.0,
		0.0
	]);
	const x = new Complex128Array([
		2.0,
		0.0,
		0.0,
		0.0,
		4.0,
		0.0,
		0.0,
		0.0,
		6.0,
		0.0
	]);
	const y = new Float64Array([
		0.0,
		0.0,
		0.0
	]);

	// Expected: y[i] = |A(i,i)|*|x[i]| = [1*2, 2*4, 3*6]
	zla_gbamv( 'transpose', 3, 3, 0, 0, 1.0, AB, 1, 1, 0, x, 2, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, [ 2.0, 8.0, 18.0 ], 1e-12, 'y' );
});

test( 'zla_gbamv: y[iy]==0 with beta!=0, notrans, alpha=0 (symb zero)', function t() {
	const AB = new Complex128Array([
		1.0,
		0.0,
		2.0,
		0.0,
		3.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		0.0,
		1.0,
		0.0,
		1.0,
		0.0
	]);
	const y = new Float64Array([
		0.0,
		0.0,
		0.0
	]);
	zla_gbamv( 'no-transpose', 3, 3, 0, 0, 0.0, AB, 1, 1, 0, x, 1, 0, 2.0, y, 1, 0 );
	assert.equal( y[ 0 ], 0.0 );
	assert.equal( y[ 1 ], 0.0 );
	assert.equal( y[ 2 ], 0.0 );
});

test( 'zla_gbamv: y[iy]==0 with beta!=0, trans, alpha=0 (symb zero)', function t() {
	const AB = new Complex128Array([
		1.0,
		0.0,
		2.0,
		0.0,
		3.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		0.0,
		1.0,
		0.0,
		1.0,
		0.0
	]);
	const y = new Float64Array([
		0.0,
		0.0,
		0.0
	]);
	zla_gbamv( 'transpose', 3, 3, 0, 0, 0.0, AB, 1, 1, 0, x, 1, 0, 2.0, y, 1, 0 );
	assert.equal( y[ 0 ], 0.0 );
	assert.equal( y[ 1 ], 0.0 );
	assert.equal( y[ 2 ], 0.0 );
});

test( 'zla_gbamv: transpose with y[iy]<0 beta=1 exercises abs(y)', function t() {
	const AB = new Complex128Array([
		1.0,
		0.0,
		2.0,
		0.0,
		3.0,
		0.0
	]);
	const x = new Complex128Array([
		1.0,
		0.0,
		1.0,
		0.0,
		1.0,
		0.0
	]);
	const y = new Float64Array([
		-1.0,
		-2.0,
		-3.0
	]);

	// Expected: y[i] = |y_in| + |a_ii| (+ safe1 perturbation)
	zla_gbamv( 'transpose', 3, 3, 0, 0, 1.0, AB, 1, 1, 0, x, 1, 0, 1.0, y, 1, 0 );
	assert.ok( y[ 0 ] > 1.99 && y[ 0 ] < 2.01 );
	assert.ok( y[ 1 ] > 3.99 && y[ 1 ] < 4.01 );
	assert.ok( y[ 2 ] > 5.99 && y[ 2 ] < 6.01 );
});

// SIGN( SAFE1, Y ) WITH Y = -0 (ticket 0153) //

// Cases `sign_zero_*` of the fixture print Y as hex bit patterns: Y( IY ) = -0 reaches Y( IY ) + SIGN( SAFE1, Y( IY ) ), so gfortran gives -SAFE1.
const SIGN_ZERO_CASES = readFileSync( new URL( '../../../../test/fixtures/zla_gbamv.jsonl', import.meta.url ), 'utf8' ).trim().split( '\n' ).map( function parse( line ) {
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
* Runs the inputs of `test_zla_gbamv.f90`'s `sign_zero_cases` and asserts `y` matches gfortran bit for bit: case `beta` underflows `beta*|y|` to -0 (`alpha = 0`, `beta < 0`), case `alpha` starts from `y = -0` and underflows `alpha*|x|*|A|` to -0 (`alpha < 0`).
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
	const A = new Complex128Array( 6 );
	for ( let k = 0; k < 6; k++ ) {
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
	zla_gbamv( op, 2, 2, 1, 1, alpha, A, 1, 3, 0, x, strideX, 0, beta, y, 1, 0 );
	for ( let k = 0; k < 2; k++ ) {
		const expected = fromHex( tc.bits[ k ] );
		assert.ok( Object.is( y[ k ], expected ), name + ': y[' + k + ']: expected ' + expected + ', got ' + y[ k ] );
		assert.ok( expected < 0.0, name + ': y[' + k + '] is -SAFE1' );
	}
}

test( 'zla_gbamv: y = -0 at SIGN( SAFE1, Y ) gives -SAFE1, as gfortran (both operations, strideX = 1 and 2)', function t() {
	const ops = [ 'no-transpose', 'transpose' ];
	const labels = [ 'n', 't' ];
	for ( let i = 0; i < 2; i++ ) {
		for ( let sx = 1; sx <= 2; sx++ ) {
			checkSignZeroCase( ops[ i ], labels[ i ], sx, 'beta' );
			checkSignZeroCase( ops[ i ], labels[ i ], sx, 'alpha' );
		}
	}
});


// LAYOUT INVARIANCE (ticket 0005) //

/**
* Copies a column-major complex `rows`-by-`cols` matrix into NaN-filled storage at the given strides and offset (in complex elements).
*
* @private
* @param {Array<number>} A - interleaved compact column-major matrix
* @param {NonNegativeInteger} rows - number of rows
* @param {NonNegativeInteger} cols - number of columns
* @param {integer} s1 - row stride
* @param {integer} s2 - column stride
* @param {NonNegativeInteger} offset - index of element (0,0)
* @returns {Complex128Array} poisoned copy
*/
function poisonMatrix( A, rows, cols, s1, s2, offset ) {
	const out = new Float64Array( 2 * ( offset + ( ( rows - 1 ) * Math.abs( s1 ) ) + ( ( cols - 1 ) * Math.abs( s2 ) ) + 9 ) ).fill( NaN );
	for ( let j = 0; j < cols; j++ ) {
		for ( let i = 0; i < rows; i++ ) {
			const k = offset + ( i * s1 ) + ( j * s2 );
			out[ 2 * k ] = A[ 2 * ( i + ( j * rows ) ) ];
			out[ ( 2 * k ) + 1 ] = A[ ( 2 * ( i + ( j * rows ) ) ) + 1 ];
		}
	}
	return new Complex128Array( out.buffer );
}

/**
* Copies an interleaved complex vector into NaN-filled storage so that element `k` sits at `offset + k*stride` (in complex elements).
*
* @private
* @param {Array<number>} v - interleaved compact vector
* @param {integer} stride - stride
* @param {NonNegativeInteger} offset - index of element 0
* @returns {Complex128Array} poisoned copy
*/
function poisonComplexVector( v, stride, offset ) {
	const n = v.length / 2;
	const out = new Float64Array( 2 * ( offset + ( ( n - 1 ) * Math.abs( stride ) ) + 9 ) ).fill( NaN );
	for ( let k = 0; k < n; k++ ) {
		out[ 2 * ( offset + ( k * stride ) ) ] = v[ 2 * k ];
		out[ ( 2 * ( offset + ( k * stride ) ) ) + 1 ] = v[ ( 2 * k ) + 1 ];
	}
	return new Complex128Array( out.buffer );
}

/**
* Copies a real vector into NaN-filled storage so that element `k` sits at `offset + k*stride`.
*
* @private
* @param {Array<number>} v - compact vector
* @param {integer} stride - stride
* @param {NonNegativeInteger} offset - index of element 0
* @returns {Float64Array} poisoned copy
*/
function poisonRealVector( v, stride, offset ) {
	const out = new Float64Array( offset + ( ( v.length - 1 ) * Math.abs( stride ) ) + 9 ).fill( NaN );
	for ( let k = 0; k < v.length; k++ ) {
		out[ offset + ( k * stride ) ] = v[ k ];
	}
	return out;
}

/**
* Reads `n` elements at `offset + k*stride`.
*
* @private
* @param {Float64Array} v - strided vector
* @param {NonNegativeInteger} n - number of elements
* @param {integer} stride - stride
* @param {NonNegativeInteger} offset - index of element 0
* @returns {Array<number>} elements
*/
function gather( v, n, stride, offset ) {
	const out = [];
	for ( let k = 0; k < n; k++ ) {
		out.push( v[ offset + ( k * stride ) ] );
	}
	return out;
}

test( 'zla_gbamv: results do not depend on the strides and offsets of AB, x and y (NaN in every unused slot)', function t() {
	const tc = findCase( 'notrans_basic' );
	const layouts = [
		// [ strideAB1, strideAB2, offsetAB, strideX, offsetX, strideY, offsetY ]
		[ 2, 8, 5, 2, 3, 2, 1 ],
		[ 2, 8, 5, -2, 9, -3, 11 ],
		[ -1, 5, 3, 3, 0, -2, 6 ]
	];
	const ops = [ 'no-transpose', 'transpose', 'conjugate-transpose' ];
	const y0 = [ 1.0, -2.0, 3.0, -0.5 ];
	for ( const op of ops ) {
		const ref = new Float64Array( y0 );
		zla_gbamv( op, 4, 4, 1, 2, 1.5, new Complex128Array( tc.AB ), 1, 4, 0, new Complex128Array( tc.x ), 1, 0, 0.5, ref, 1, 0 );
		for ( const [ sa1, sa2, oa, sx, ox, sy, oy ] of layouts ) {
			const AB = poisonMatrix( tc.AB, 4, 4, sa1, sa2, oa );
			const x = poisonComplexVector( tc.x, sx, ox );
			const y = poisonRealVector( y0, sy, oy );
			zla_gbamv( op, 4, 4, 1, 2, 1.5, AB, sa1, sa2, oa, x, sx, ox, 0.5, y, sy, oy );
			assert.deepStrictEqual( gather( y, 4, sy, oy ), Array.from( ref ), op + ' layout ' + [ sa1, sa2, oa, sx, ox, sy, oy ].join( ',' ) );
		}
	}
});

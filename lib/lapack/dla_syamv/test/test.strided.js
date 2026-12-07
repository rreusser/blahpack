/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, camelcase, max-len */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import dla_syamv from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'dla_syamv.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
	return JSON.parse( line );
});

// Fortran stores the 3x3 symmetric matrix column-major in A(4,4) with LDA=4; column-major flattening uses strideA1=1, strideA2=4.
const A3 = new Float64Array( [ 1.0, -2.0, 3.0, 0.0, -2.0, 5.0, -6.0, 0.0, 3.0, -6.0, 9.0, 0.0 ] );


// FUNCTIONS //

/**
* Locates a named fixture case.
*
* @private
* @param {string} name - case name
* @returns {Object} case
*/
function findCase( name ) {
	return fixture.find( function find( t ) {
		return t.name === name;
	});
}

/**
* Asserts a scalar is within a relative tolerance.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - relative tolerance
* @param {string} msg - message prefix
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts two arrays are elementwise close.
*
* @private
* @param {Float64Array} actual - actual array
* @param {Array} expected - expected array
* @param {number} tol - relative tolerance
* @param {string} msg - message prefix
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}


// TESTS //

test( 'dla_syamv: upper_basic (alpha=1, beta=0)', function t() {
	const tc = findCase( 'upper_basic' );
	const x = new Float64Array( [ 1.0, -2.0, 3.0 ] );
	const y = new Float64Array( [ 0.0, 0.0, 0.0 ] );
	dla_syamv( 'upper', 3, 1.0, A3, 1, 4, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dla_syamv: lower_basic (alpha=1, beta=0)', function t() {
	const tc = findCase( 'lower_basic' );
	const x = new Float64Array( [ 1.0, -2.0, 3.0 ] );
	const y = new Float64Array( [ 0.0, 0.0, 0.0 ] );
	dla_syamv( 'lower', 3, 1.0, A3, 1, 4, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dla_syamv: upper_scaled (alpha=2, beta=0.5)', function t() {
	const tc = findCase( 'upper_scaled' );
	const x = new Float64Array( [ 1.0, -2.0, 3.0 ] );
	const y = new Float64Array( [ -1.0, 2.0, -3.0 ] );
	dla_syamv( 'upper', 3, 2.0, A3, 1, 4, 0, x, 1, 0, 0.5, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dla_syamv: lower_scaled (alpha=2, beta=0.5)', function t() {
	const tc = findCase( 'lower_scaled' );
	const x = new Float64Array( [ 1.0, -2.0, 3.0 ] );
	const y = new Float64Array( [ -1.0, 2.0, -3.0 ] );
	dla_syamv( 'lower', 3, 2.0, A3, 1, 4, 0, x, 1, 0, 0.5, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dla_syamv: quick return n=0', function t() {
	const tc = findCase( 'quick_return_n_zero' );
	const x = new Float64Array( [ 1.0, -2.0, 3.0 ] );
	const y = new Float64Array( [ 99.0, 99.0, 99.0 ] );
	dla_syamv( 'upper', 0, 1.0, A3, 1, 4, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dla_syamv: alpha=0, beta=1 quick return', function t() {
	const tc = findCase( 'alpha_zero_beta_one' );
	const x = new Float64Array( [ 1.0, -2.0, 3.0 ] );
	const y = new Float64Array( [ 7.0, 8.0, 9.0 ] );
	dla_syamv( 'upper', 3, 0.0, A3, 1, 4, 0, x, 1, 0, 1.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dla_syamv: alpha=0, beta=2 (scale |y| only)', function t() {
	const tc = findCase( 'alpha_zero_beta_two' );
	const x = new Float64Array( [ 1.0, -2.0, 3.0 ] );
	const y = new Float64Array( [ -1.0, 2.0, -3.0 ] );
	dla_syamv( 'upper', 3, 0.0, A3, 1, 4, 0, x, 1, 0, 2.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dla_syamv: upper with negative incy', function t() {
	const tc = findCase( 'upper_negincy' );
	const x = new Float64Array( [ 1.0, -2.0, 3.0 ] );
	const y = new Float64Array( [ 10.0, 20.0, 30.0 ] );

	// With strideY=-1, offsetY=2 (start at last element, walk backward).
	dla_syamv( 'upper', 3, 1.0, A3, 1, 4, 0, x, 1, 0, 1.0, y, -1, 2 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dla_syamv: lower with non-unit incx=2', function t() {
	const tc = findCase( 'lower_incx2' );

	// x with stride 2: [1, *, -2, *, 3]
	const x = new Float64Array( [ 1.0, 0.0, -2.0, 0.0, 3.0 ] );
	const y = new Float64Array( [ 0.0, 0.0, 0.0 ] );
	dla_syamv( 'lower', 3, 1.0, A3, 1, 4, 0, x, 2, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dla_syamv: upper with negative incx and negative incy', function t() {
	const tc = findCase( 'upper_negincx_negincy' );
	const x = new Float64Array( [ 1.0, -2.0, 3.0 ] );
	const y = new Float64Array( [ 1.0, 2.0, 3.0 ] );

	// strideX=-1 offsetX=2, strideY=-1 offsetY=2
	dla_syamv( 'upper', 3, 1.0, A3, 1, 4, 0, x, -1, 2, 1.0, y, -1, 2 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dla_syamv: symbolic zero upper (zero matrix, zero y)', function t() {
	const tc = findCase( 'symbolic_zero_upper' );
	const Az = new Float64Array( 12 ); // all zeros
	const x = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	const y = new Float64Array( [ 0.0, 0.0, 0.0 ] );
	dla_syamv( 'upper', 3, 1.0, Az, 1, 4, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );

	// Must remain exactly zero (no perturbation).
	assert.equal( y[ 0 ], 0.0, 'y[0] is exactly zero' );
	assert.equal( y[ 1 ], 0.0, 'y[1] is exactly zero' );
	assert.equal( y[ 2 ], 0.0, 'y[2] is exactly zero' );
});

test( 'dla_syamv: symbolic zero lower (zero matrix, zero y)', function t() {
	const tc = findCase( 'symbolic_zero_lower' );
	const Az = new Float64Array( 12 );
	const x = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	const y = new Float64Array( [ 0.0, 0.0, 0.0 ] );
	dla_syamv( 'lower', 3, 1.0, Az, 1, 4, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
	assert.equal( y[ 0 ], 0.0, 'y[0] is exactly zero' );
});

test( 'dla_syamv: n=1 upper', function t() {
	const tc = findCase( 'n_one_upper' );
	const A1 = new Float64Array( [ 4.0, 0.0, 0.0, 0.0 ] );
	const x = new Float64Array( [ -2.0 ] );
	const y = new Float64Array( [ 0.0 ] );
	dla_syamv( 'upper', 1, 1.0, A1, 1, 4, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dla_syamv: n=1 lower', function t() {
	const tc = findCase( 'n_one_lower' );
	const A1 = new Float64Array( [ 4.0, 0.0, 0.0, 0.0 ] );
	const x = new Float64Array( [ -2.0 ] );
	const y = new Float64Array( [ 0.0 ] );
	dla_syamv( 'lower', 1, 1.0, A1, 1, 4, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

test( 'dla_syamv (strided): throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		dla_syamv( 'invalid', 3, 1.0, A3, 1, 4, 0, new Float64Array( 3 ), 1, 0, 0.0, new Float64Array( 3 ), 1, 0 );
	}, TypeError );
});

test( 'dla_syamv (strided): throws RangeError for N < 0', function t() {
	assert.throws( function throws() {
		dla_syamv( 'upper', -1, 1.0, A3, 1, 4, 0, new Float64Array( 3 ), 1, 0, 0.0, new Float64Array( 3 ), 1, 0 );
	}, RangeError );
});

test( 'dla_syamv (strided): throws RangeError for strideX === 0', function t() {
	assert.throws( function throws() {
		dla_syamv( 'upper', 3, 1.0, A3, 1, 4, 0, new Float64Array( 3 ), 0, 0, 0.0, new Float64Array( 3 ), 1, 0 );
	}, RangeError );
});

test( 'dla_syamv (strided): throws RangeError for strideY === 0', function t() {
	assert.throws( function throws() {
		dla_syamv( 'upper', 3, 1.0, A3, 1, 4, 0, new Float64Array( 3 ), 1, 0, 0.0, new Float64Array( 3 ), 0, 0 );
	}, RangeError );
});

test( 'dla_syamv: symbolic zero retained with nonzero |A| but zero x and zero y (beta=0)', function t() {
	// When alpha=0 and beta=0, and y=0, entry stays symbolically zero.
	const x = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const y = new Float64Array( [ 0.0, 0.0, 0.0 ] );
	dla_syamv( 'upper', 3, 0.0, A3, 1, 4, 0, x, 1, 0, 0.0, y, 1, 0 );
	assert.equal( y[ 0 ], 0.0, 'y[0] is exactly zero' );
	assert.equal( y[ 1 ], 0.0, 'y[1] is exactly zero' );
	assert.equal( y[ 2 ], 0.0, 'y[2] is exactly zero' );
});

// SIGN( SAFE1, Y ) WITH Y = -0 (ticket 0153) //

// Cases `sign_zero_*` of the fixture print Y as hex bit patterns: Y( IY ) = -0 reaches Y( IY ) + SIGN( SAFE1, Y( IY ) ), so gfortran gives -SAFE1.
const SIGN_ZERO_CASES = readFileSync( new URL( '../../../../test/fixtures/dla_syamv.jsonl', import.meta.url ), 'utf8' ).trim().split( '\n' ).map( function parse( line ) {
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
* Runs the inputs of `test_dla_syamv.f90`'s `sign_zero_cases` and asserts `y` matches gfortran bit for bit: case `beta` underflows `beta*|y|` to -0 (`alpha = 0`, `beta < 0`), case `alpha` starts from `y = -0` and underflows `alpha*|x|*|A|` to -0 (`alpha < 0`).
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
	const A = new Float64Array( 4 ).fill( 1.0 );
	const x = new Float64Array( 4 ).fill( 1.0e-300 );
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
	dla_syamv( op, 2, alpha, A, 1, 2, 0, x, strideX, 0, beta, y, 1, 0 );
	for ( let k = 0; k < 2; k++ ) {
		const expected = fromHex( tc.bits[ k ] );
		assert.ok( Object.is( y[ k ], expected ), name + ': y[' + k + ']: expected ' + expected + ', got ' + y[ k ] );
		assert.ok( expected < 0.0, name + ': y[' + k + '] is -SAFE1' );
	}
}

test( 'dla_syamv: y = -0 at SIGN( SAFE1, Y ) gives -SAFE1, as gfortran (both operations, strideX = 1 and 2)', function t() {
	const ops = [ 'upper', 'lower' ];
	const labels = [ 'u', 'l' ];
	for ( let i = 0; i < 2; i++ ) {
		for ( let sx = 1; sx <= 2; sx++ ) {
			checkSignZeroCase( ops[ i ], labels[ i ], sx, 'beta' );
			checkSignZeroCase( ops[ i ], labels[ i ], sx, 'alpha' );
		}
	}
});

/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, camelcase, max-len, require-jsdoc, max-statements-per-line */

// MODULES //

import test from 'node:test';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import dla_gbamv from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'dla_gbamv.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) { return JSON.parse( line ); } );


// FUNCTIONS //

function findCase( name ) {
	return fixture.find( function find( t ) { return t.name === name; } );
}

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

// Build the column-major band storage for a 4x4 tridiagonal matrix:
//   [  1  -2   0   0 ]
//   [  3   4  -5   0 ]
//   [  0  -6   7   8 ]
//   [  0   0  -9  10 ]
// KL=1, KU=1, LDAB=3.
function tridiagAB() {
	const AB = new Float64Array( 3 * 4 );

	// Col 0 (j=0)
	AB[ 1 ] = 1.0;   // band row 1 = diag
	AB[ 2 ] = 3.0;   // band row 2 = subdiag

	// Col 1 (j=1)
	AB[ 3 ] = -2.0;  // band row 0 = superdiag
	AB[ 4 ] = 4.0;
	AB[ 5 ] = -6.0;

	// Col 2 (j=2)
	AB[ 6 ] = -5.0;
	AB[ 7 ] = 7.0;
	AB[ 8 ] = -9.0;

	// Col 3 (j=3)
	AB[ 9 ] = 8.0;
	AB[ 10 ] = 10.0;
	return AB;
}

// Lower-banded 4x4 with KL=2 KU=0, LDAB=3:
//   [ 1  0  0  0 ]
//   [ 2  3  0  0 ]
//   [ 4  5  6  0 ]
//   [ 0  7  8  9 ]
function lowerAB() {
	const AB = new Float64Array( 3 * 4 );
	AB[ 0 ] = 1.0; AB[ 1 ] = 2.0; AB[ 2 ] = 4.0;
	AB[ 3 ] = 3.0; AB[ 4 ] = 5.0; AB[ 5 ] = 7.0;
	AB[ 6 ] = 6.0; AB[ 7 ] = 8.0;
	AB[ 9 ] = 9.0;
	return AB;
}

// Upper-banded 4x4 with KL=0 KU=2, LDAB=3:
//   [ 1  2  3  0 ]
//   [ 0  4  5  6 ]
//   [ 0  0  7  8 ]
//   [ 0  0  0  9 ]
function upperAB() {
	const AB = new Float64Array( 3 * 4 );
	AB[ 2 ] = 1.0;
	AB[ 4 ] = 2.0; AB[ 5 ] = 4.0;
	AB[ 6 ] = 3.0; AB[ 7 ] = 5.0; AB[ 8 ] = 7.0;
	AB[ 9 ] = 6.0; AB[ 10 ] = 8.0; AB[ 11 ] = 9.0;
	return AB;
}

// Test 1
test( 'dla_gbamv: notrans_kl1_ku1', function t() {
	const tc = findCase( 'notrans_kl1_ku1' );
	const AB = tridiagAB();
	const x = new Float64Array( [ 1.0, -2.0, 3.0, -4.0 ] );
	const y = new Float64Array( 4 );
	dla_gbamv( 'no-transpose', 4, 4, 1, 1, 1.0, AB, 1, 3, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

// Test 2
test( 'dla_gbamv: trans_kl1_ku1', function t() {
	const tc = findCase( 'trans_kl1_ku1' );
	const AB = tridiagAB();
	const x = new Float64Array( [ 1.0, -2.0, 3.0, -4.0 ] );
	const y = new Float64Array( 4 );
	dla_gbamv( 'transpose', 4, 4, 1, 1, 1.0, AB, 1, 3, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

// Test 3
test( 'dla_gbamv: notrans_scaled', function t() {
	const tc = findCase( 'notrans_scaled' );
	const AB = tridiagAB();
	const x = new Float64Array( [ 1.0, -2.0, 3.0, -4.0 ] );
	const y = new Float64Array( [ -1.0, 2.0, -3.0, 4.0 ] );
	dla_gbamv( 'no-transpose', 4, 4, 1, 1, 2.0, AB, 1, 3, 0, x, 1, 0, 0.5, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

// Test 4
test( 'dla_gbamv: trans_scaled', function t() {
	const tc = findCase( 'trans_scaled' );
	const AB = tridiagAB();
	const x = new Float64Array( [ 1.0, -2.0, 3.0, -4.0 ] );
	const y = new Float64Array( [ -1.0, 2.0, -3.0, 4.0 ] );
	dla_gbamv( 'transpose', 4, 4, 1, 1, 2.0, AB, 1, 3, 0, x, 1, 0, 0.5, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

// Test 5
test( 'dla_gbamv: notrans_kl2_ku0', function t() {
	const tc = findCase( 'notrans_kl2_ku0' );
	const AB = lowerAB();
	const x = new Float64Array( [ 1.0, -1.0, 2.0, -2.0 ] );
	const y = new Float64Array( 4 );
	dla_gbamv( 'no-transpose', 4, 4, 2, 0, 1.0, AB, 1, 3, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

// Test 6
test( 'dla_gbamv: trans_kl2_ku0', function t() {
	const tc = findCase( 'trans_kl2_ku0' );
	const AB = lowerAB();
	const x = new Float64Array( [ 1.0, -1.0, 2.0, -2.0 ] );
	const y = new Float64Array( 4 );
	dla_gbamv( 'transpose', 4, 4, 2, 0, 1.0, AB, 1, 3, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

// Test 7
test( 'dla_gbamv: notrans_kl0_ku2', function t() {
	const tc = findCase( 'notrans_kl0_ku2' );
	const AB = upperAB();
	const x = new Float64Array( [ 1.0, -1.0, 2.0, -2.0 ] );
	const y = new Float64Array( 4 );
	dla_gbamv( 'no-transpose', 4, 4, 0, 2, 1.0, AB, 1, 3, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

// Test 8
test( 'dla_gbamv: trans_kl0_ku2', function t() {
	const tc = findCase( 'trans_kl0_ku2' );
	const AB = upperAB();
	const x = new Float64Array( [ 1.0, -1.0, 2.0, -2.0 ] );
	const y = new Float64Array( 4 );
	dla_gbamv( 'transpose', 4, 4, 0, 2, 1.0, AB, 1, 3, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

// Test 9
test( 'dla_gbamv: alpha_zero_beta_one', function t() {
	const tc = findCase( 'alpha_zero_beta_one' );
	const AB = tridiagAB();
	const x = new Float64Array( [ 1.0, -2.0, 3.0, -4.0 ] );
	const y = new Float64Array( [ 7.0, 8.0, 9.0, 10.0 ] );
	dla_gbamv( 'no-transpose', 4, 4, 1, 1, 0.0, AB, 1, 3, 0, x, 1, 0, 1.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

// Test 10
test( 'dla_gbamv: alpha_zero_beta_two', function t() {
	const tc = findCase( 'alpha_zero_beta_two' );
	const AB = tridiagAB();
	const x = new Float64Array( [ 1.0, -2.0, 3.0, -4.0 ] );
	const y = new Float64Array( [ -1.0, 2.0, -3.0, 4.0 ] );
	dla_gbamv( 'no-transpose', 4, 4, 1, 1, 0.0, AB, 1, 3, 0, x, 1, 0, 2.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

// Test 11: symbolic zero row (row 0 of A is all zero, y(0)=0 → no perturbation)
test( 'dla_gbamv: symbolic_zero_row', function t() {
	const tc = findCase( 'symbolic_zero_row' );
	const AB = new Float64Array( 3 * 4 );
	const x = new Float64Array( [ 1.0, -2.0, 3.0, -4.0 ] );
	const y = new Float64Array( 4 );
	AB[ 2 ] = 3.0;
	AB[ 4 ] = 4.0;
	AB[ 5 ] = -6.0;
	AB[ 6 ] = -5.0;
	AB[ 7 ] = 7.0;
	AB[ 8 ] = -9.0;
	AB[ 9 ] = 8.0;
	AB[ 10 ] = 10.0;
	dla_gbamv( 'no-transpose', 4, 4, 1, 1, 1.0, AB, 1, 3, 0, x, 1, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
	assert.equal( y[ 0 ], 0.0, 'y[0] stays exactly zero (symbolic zero)' );
});

// Test 12: non-unit incx
test( 'dla_gbamv: notrans_incx2', function t() {
	const tc = findCase( 'notrans_incx2' );
	const AB = tridiagAB();
	const x = new Float64Array( [ 1.0, 0.0, -2.0, 0.0, 3.0, 0.0, -4.0 ] );
	const y = new Float64Array( 4 );
	dla_gbamv( 'no-transpose', 4, 4, 1, 1, 1.0, AB, 1, 3, 0, x, 2, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

// Test 13: negative strides, transpose
test( 'dla_gbamv: trans_negincx_negincy', function t() {
	const tc = findCase( 'trans_negincx_negincy' );
	const AB = tridiagAB();

	// Fortran x = [1,-2,3,-4], strideX=-1 in Fortran uses KX=N=4 (last).

	// Wrapper should pass offsetX = N-1 = 3 (last index) for 0-based.
	const x = new Float64Array( [ 1.0, -2.0, 3.0, -4.0 ] );
	const y = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	dla_gbamv( 'transpose', 4, 4, 1, 1, 1.0, AB, 1, 3, 0, x, -1, 3, 1.0, y, -1, 3 );
	assertArrayClose( y, tc.y, 1e-14, 'y' );
});

// Additional tests for coverage: quick returns and alpha=0 non-beta=1
test( 'dla_gbamv: rejects M=0 (reference requires kl <= M-1, INFO=4)', function t() {
	const AB = new Float64Array( 3 );
	const x = new Float64Array( [ 1.0 ] );
	const y = new Float64Array( [ 99.0 ] );
	assert.throws( function throws() {
		dla_gbamv( 'no-transpose', 0, 4, 0, 0, 1.0, AB, 1, 3, 0, x, 1, 0, 0.0, y, 1, 0 );
	}, RangeError );
});

test( 'dla_gbamv: rejects N=0 (reference requires ku <= N-1, INFO=5)', function t() {
	const AB = new Float64Array( 3 );
	const x = new Float64Array( [ 1.0 ] );
	const y = new Float64Array( [ 99.0 ] );
	assert.throws( function throws() {
		dla_gbamv( 'no-transpose', 4, 0, 0, 0, 1.0, AB, 1, 3, 0, x, 1, 0, 0.0, y, 1, 0 );
	}, RangeError );
});

// Transpose with incx!=1 and beta=0
test( 'dla_gbamv: trans_incx2_beta_zero', function t() {
	const expected = [ 7.0, 28.0, 46.0, 28.0 ];
	const AB = tridiagAB();
	const x = new Float64Array( [ 1.0, 0.0, -2.0, 0.0, 3.0, 0.0, -4.0 ] );
	const y = new Float64Array( 4 );
	dla_gbamv( 'transpose', 4, 4, 1, 1, 1.0, AB, 1, 3, 0, x, 2, 0, 0.0, y, 1, 0 );
	assertArrayClose( y, expected, 1e-12, 'y' );
});

// SIGN( SAFE1, Y ) WITH Y = -0 (ticket 0153) //

// Cases `sign_zero_*` of the fixture print Y as hex bit patterns: Y( IY ) = -0 reaches Y( IY ) + SIGN( SAFE1, Y( IY ) ), so gfortran gives -SAFE1.
const SIGN_ZERO_CASES = readFileSync( new URL( '../../../../test/fixtures/dla_gbamv.jsonl', import.meta.url ), 'utf8' ).trim().split( '\n' ).map( function parse( line ) {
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
* Runs the inputs of `test_dla_gbamv.f90`'s `sign_zero_cases` and asserts `y` matches gfortran bit for bit: case `beta` underflows `beta*|y|` to -0 (`alpha = 0`, `beta < 0`), case `alpha` starts from `y = -0` and underflows `alpha*|x|*|A|` to -0 (`alpha < 0`).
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
	const A = new Float64Array( 6 ).fill( 1.0 );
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
	dla_gbamv( op, 2, 2, 1, 1, alpha, A, 1, 3, 0, x, strideX, 0, beta, y, 1, 0 );
	for ( let k = 0; k < 2; k++ ) {
		const expected = fromHex( tc.bits[ k ] );
		assert.ok( Object.is( y[ k ], expected ), name + ': y[' + k + ']: expected ' + expected + ', got ' + y[ k ] );
		assert.ok( expected < 0.0, name + ': y[' + k + '] is -SAFE1' );
	}
}

test( 'dla_gbamv: y = -0 at SIGN( SAFE1, Y ) gives -SAFE1, as gfortran (both operations, strideX = 1 and 2)', function t() {
	const ops = [ 'no-transpose', 'transpose' ];
	const labels = [ 'n', 't' ];
	for ( let i = 0; i < 2; i++ ) {
		for ( let sx = 1; sx <= 2; sx++ ) {
			checkSignZeroCase( ops[ i ], labels[ i ], sx, 'beta' );
			checkSignZeroCase( ops[ i ], labels[ i ], sx, 'alpha' );
		}
	}
});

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

// Test 12: non-unit incx. The reference resets JX = KX on every row, so its fixture `notrans_incx2` ([5, 26, 44, 29]) reads x from its first element for rows 2 and 3; x is read at element j here, as with incx = 1 (ticket 0005).
test( 'dla_gbamv: notrans_incx2 reads x at element j, as with strideX = 1', function t() {
	const AB = tridiagAB();
	const x = new Float64Array( [ 1.0, 0.0, -2.0, 0.0, 3.0, 0.0, -4.0 ] );
	const y = new Float64Array( 4 );
	dla_gbamv( 'no-transpose', 4, 4, 1, 1, 1.0, AB, 1, 3, 0, x, 2, 0, 0.0, y, 1, 0 );

	// |A|*|x| with |x| = [1, 2, 3, 4]:
	assertArrayClose( y, [ 5.0, 26.0, 65.0, 67.0 ], 1e-14, 'y' );
});

// Test 13: negative strides, transpose. The reference's fixture `trans_negincx_negincy` ([63, 61, 35, 17]) carries the same JX = KX reset (ticket 0005).
test( 'dla_gbamv: trans_negincx_negincy', function t() {
	const AB = tridiagAB();

	// Offsets index the first element of x and y: logical x = [-4, 3, -2, 1], logical y = [4, 3, 2, 1].
	const x = new Float64Array( [ 1.0, -2.0, 3.0, -4.0 ] );
	const y = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	dla_gbamv( 'transpose', 4, 4, 1, 1, 1.0, AB, 1, 3, 0, x, -1, 3, 1.0, y, -1, 3 );

	// Logical y = |y| + |A^T|*|x| = [17, 35, 40, 27], stored backwards:
	assertArrayClose( y, [ 27.0, 40.0, 35.0, 17.0 ], 1e-14, 'y' );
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

// Transpose with incx!=1 and beta=0: |A^T|*|x| with |x| = [1, 2, 3, 4]
test( 'dla_gbamv: trans_incx2_beta_zero', function t() {
	const expected = [ 7.0, 28.0, 67.0, 64.0 ];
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


// LAYOUT INVARIANCE (ticket 0005) //

/**
* Copies a column-major `rows`-by-`cols` matrix into NaN-filled storage at the given strides and offset.
*
* @private
* @param {Float64Array} A - compact column-major matrix
* @param {NonNegativeInteger} rows - number of rows
* @param {NonNegativeInteger} cols - number of columns
* @param {integer} s1 - row stride
* @param {integer} s2 - column stride
* @param {NonNegativeInteger} offset - index of element (0,0)
* @returns {Float64Array} poisoned copy
*/
function poisonMatrix( A, rows, cols, s1, s2, offset ) {
	const out = new Float64Array( offset + ( ( rows - 1 ) * Math.abs( s1 ) ) + ( ( cols - 1 ) * Math.abs( s2 ) ) + 9 ).fill( NaN );
	for ( let j = 0; j < cols; j++ ) {
		for ( let i = 0; i < rows; i++ ) {
			out[ offset + ( i * s1 ) + ( j * s2 ) ] = A[ i + ( j * rows ) ];
		}
	}
	return out;
}

/**
* Copies a vector into NaN-filled storage so that element `k` sits at `offset + k*stride`.
*
* @private
* @param {Float64Array} v - compact vector
* @param {integer} stride - stride
* @param {NonNegativeInteger} offset - index of element 0
* @returns {Float64Array} poisoned copy
*/
function poisonVector( v, stride, offset ) {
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

test( 'dla_gbamv: results do not depend on the strides and offsets of AB, x and y (NaN in every unused slot)', function t() {
	const bands = [
		[ tridiagAB, 1, 1 ],
		[ lowerAB, 2, 0 ],
		[ upperAB, 0, 2 ]
	];
	const layouts = [
		// [ strideAB1, strideAB2, offsetAB, strideX, offsetX, strideY, offsetY ]
		[ 2, 6, 5, 2, 3, 2, 1 ],
		[ 2, 6, 5, -2, 9, -3, 11 ],
		[ -1, 4, 2, 3, 0, -2, 6 ]
	];
	const ops = [ 'no-transpose', 'transpose' ];
	for ( const [ mk, kl, ku ] of bands ) {
		for ( const op of ops ) {
			const AB = mk();
			const x = new Float64Array( [ 1.0, -2.0, 3.0, -4.0 ] );
			const y0 = new Float64Array( [ -1.0, 2.0, -3.0, 4.0 ] );
			const ref = new Float64Array( y0 );
			dla_gbamv( op, 4, 4, kl, ku, 2.0, AB, 1, 3, 0, x, 1, 0, 0.5, ref, 1, 0 );
			for ( const [ sa1, sa2, oa, sx, ox, sy, oy ] of layouts ) {
				const PAB = poisonMatrix( AB, 3, 4, sa1, sa2, oa );
				const px = poisonVector( x, sx, ox );
				const py = poisonVector( y0, sy, oy );
				dla_gbamv( op, 4, 4, kl, ku, 2.0, PAB, sa1, sa2, oa, px, sx, ox, 0.5, py, sy, oy );
				assert.deepStrictEqual( gather( py, 4, sy, oy ), Array.from( ref ), op + ' kl=' + kl + ' ku=' + ku + ' layout ' + [ sa1, sa2, oa, sx, ox, sy, oy ].join( ',' ) );
			}
		}
	}
});

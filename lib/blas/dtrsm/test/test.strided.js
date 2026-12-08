/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import { readdirSync, readFileSync } from 'node:fs';
import dtrsm from './../lib/strided.js';
import { assertReference, fromHex, toHex } from './../../../../test/harness/exact.js';
const strided = dtrsm;

// FIXTURES //

import left_upper_n_n from './fixtures/left_upper_n_n.json' with { type: 'json' };
import left_lower_n_n from './fixtures/left_lower_n_n.json' with { type: 'json' };
import right_upper_n_n from './fixtures/right_upper_n_n.json' with { type: 'json' };
import unit_diag from './fixtures/unit_diag.json' with { type: 'json' };
import alpha_scale from './fixtures/alpha_scale.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import left_upper_t_n from './fixtures/left_upper_t_n.json' with { type: 'json' };
import left_lower_t_n from './fixtures/left_lower_t_n.json' with { type: 'json' };
import right_lower_n_n from './fixtures/right_lower_n_n.json' with { type: 'json' };
import right_upper_t_n from './fixtures/right_upper_t_n.json' with { type: 'json' };
import right_lower_t_n from './fixtures/right_lower_t_n.json' with { type: 'json' };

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

// All matrices 2x2, stored column-major: strideX1=1, strideX2=2

test( 'dtrsm: left, upper, no-trans, non-unit', function t() {
	const tc = left_upper_n_n;

	// A = [2 3; 0 4] col-major: [2, 0, 3, 4]
	const A = new Float64Array( [ 2, 0, 3, 4 ] );
	const B = new Float64Array( [ 8, 4, 10, 12 ] );
	dtrsm( 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( B, tc.B, 1e-14, 'left_upper_n_n' );
});

test( 'dtrsm: left, lower, no-trans, non-unit', function t() {
	const tc = left_lower_n_n;

	// A = [3 0; 2 5] col-major: [3, 2, 0, 5]
	const A = new Float64Array( [ 3, 2, 0, 5 ] );
	const B = new Float64Array( [ 6, 14, 9, 25 ] );
	dtrsm( 'left', 'lower', 'no-transpose', 'non-unit', 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( B, tc.B, 1e-14, 'left_lower_n_n' );
});

test( 'dtrsm: right, upper, no-trans, non-unit', function t() {
	const tc = right_upper_n_n;
	const A = new Float64Array( [ 2, 0, 3, 4 ] );
	const B = new Float64Array( [ 4, 6, 11, 15 ] );
	dtrsm( 'right', 'upper', 'no-transpose', 'non-unit', 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( B, tc.B, 1e-14, 'right_upper_n_n' );
});

test( 'dtrsm: unit diagonal', function t() {
	const tc = unit_diag;

	// A stored as [99, 0, 3, 99] but diag = 'unit' ignores diagonal
	const A = new Float64Array( [ 99, 0, 3, 99 ] );
	const B = new Float64Array( [ 7, 1, 10, 2 ] );
	dtrsm( 'left', 'upper', 'no-transpose', 'unit', 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( B, tc.B, 1e-14, 'unit_diag' );
});

test( 'dtrsm: alpha scaling', function t() {
	const tc = alpha_scale;
	const A = new Float64Array( [ 2, 0, 3, 4 ] );
	const B = new Float64Array( [ 8, 4, 10, 12 ] );
	dtrsm( 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, 2.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( B, tc.B, 1e-14, 'alpha_scale' );
});

test( 'dtrsm: alpha=0 zeros B', function t() {
	const tc = alpha_zero;
	const A = new Float64Array( [ 2, 0, 3, 4 ] );
	const B = new Float64Array( [ 5, 6, 7, 8 ] );
	dtrsm( 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, 0.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( B, tc.B, 1e-14, 'alpha_zero' );
});

test( 'dtrsm: left, upper, transpose, non-unit', function t() {
	const tc = left_upper_t_n;
	const A = new Float64Array( [ 2, 0, 3, 4 ] );
	const B = new Float64Array( [ 4, 11, 2, 14 ] );
	dtrsm( 'left', 'upper', 'transpose', 'non-unit', 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( B, tc.B, 1e-14, 'left_upper_t_n' );
});

test( 'dtrsm: left, lower, transpose, non-unit', function t() {
	const tc = left_lower_t_n;
	const A = new Float64Array( [ 3, 2, 0, 5 ] );
	const B = new Float64Array( [ 9, 10, 15, 19 ] );
	dtrsm( 'left', 'lower', 'transpose', 'non-unit', 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( B, tc.B, 1e-14, 'left_lower_t_n' );
});

test( 'dtrsm: right, lower, no-trans, non-unit', function t() {
	const tc = right_lower_n_n;
	const A = new Float64Array( [ 3, 2, 0, 5 ] );
	const B = new Float64Array( [ 3, 6, 10, 22 ] );
	dtrsm( 'right', 'lower', 'no-transpose', 'non-unit', 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( B, tc.B, 1e-14, 'right_lower_n_n' );
});

test( 'dtrsm: right, upper, transpose, non-unit', function t() {
	const tc = right_upper_t_n;
	const A = new Float64Array( [ 2, 0, 3, 4 ] );
	const B = new Float64Array( [ 4, 6, 14, 22 ] );
	dtrsm( 'right', 'upper', 'transpose', 'non-unit', 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( B, tc.B, 1e-14, 'right_upper_t_n' );
});

test( 'dtrsm: right, lower, transpose, non-unit', function t() {
	const tc = right_lower_t_n;
	const A = new Float64Array( [ 3, 2, 0, 5 ] );
	const B = new Float64Array( [ 6, 9, 10, 25 ] );
	dtrsm( 'right', 'lower', 'transpose', 'non-unit', 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	assertArrayClose( B, tc.B, 1e-14, 'right_lower_t_n' );
});

test( 'dtrsm: M=0 quick return', function t() {
	const B = new Float64Array( [ 99 ] );
	dtrsm( 'left', 'upper', 'no-transpose', 'non-unit', 0, 2, 1.0, new Float64Array( 4 ), 1, 1, 0, B, 1, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( B[ 0 ], 99 );
});

test( 'dtrsm: N=0 quick return', function t() {
	const B = new Float64Array( [ 99 ] );
	dtrsm( 'left', 'upper', 'no-transpose', 'non-unit', 2, 0, 1.0, new Float64Array( 4 ), 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	assert.strictEqual( B[ 0 ], 99 );
});

test( 'dtrsm: left, lower, no-trans with alpha=2', function t() {
	// Covers the alpha !== 1.0 branch in Left, Lower, No-transpose
	const A = new Float64Array( [ 3, 2, 0, 5 ] );
	const B = new Float64Array( [ 6, 14, 9, 25 ] );

	// We can verify by comparing: solve A*X = 2*B
	dtrsm( 'left', 'lower', 'no-transpose', 'non-unit', 2, 2, 2.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	// Row 1: 3*x11 = 2*6=12 => x11=4; 3*x12=2*9=18 => x12=6
	// Row 2: 2*4+5*x21=2*14=28 => x21=(28-8)/5=4; 2*6+5*x22=2*25=50 => x22=(50-12)/5=7.6 // eslint-disable-line max-len
	assertClose( B[ 0 ], 4.0, 1e-14, 'B[0]' );
	assertClose( B[ 1 ], 4.0, 1e-14, 'B[1]' );
});

test( 'dtrsm: right, upper, no-trans with alpha=2', function t() {
	// Covers the alpha !== 1.0 branch in Right, Upper, No-transpose
	const A = new Float64Array( [ 2, 0, 3, 4 ] );
	const B = new Float64Array( [ 4, 6, 11, 15 ] );
	dtrsm( 'right', 'upper', 'no-transpose', 'non-unit', 2, 2, 2.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len

	// Solve X*A = 2*B
	assertClose( B[ 0 ], 4.0, 1e-14, 'B[0]' );
	assertClose( B[ 1 ], 6.0, 1e-14, 'B[1]' );
});

test( 'dtrsm: right, lower, no-trans with alpha=2', function t() {
	// Covers the alpha !== 1.0 branch in Right, Lower, No-transpose
	const A = new Float64Array( [ 3, 2, 0, 5 ] );
	const B = new Float64Array( [ 3, 6, 10, 22 ] );
	dtrsm( 'right', 'lower', 'no-transpose', 'non-unit', 2, 2, 2.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len

	// Non-trivial result, just verify it's different from alpha=1
	assert.ok( B[ 0 ] !== 3.0, 'B should be modified' );
});

test( 'dtrsm: right, upper, transpose with alpha=2', function t() {
	// Covers the alpha !== 1.0 branch in Right, Upper, Transpose
	const A = new Float64Array( [ 2, 0, 3, 4 ] );
	const B = new Float64Array( [ 4, 6, 14, 22 ] );
	dtrsm( 'right', 'upper', 'transpose', 'non-unit', 2, 2, 2.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	assert.ok( B[ 0 ] !== 4.0, 'B should be modified' );
});

test( 'dtrsm: right, lower, transpose with alpha=2', function t() {
	// Covers the alpha !== 1.0 branch in Right, Lower, Transpose
	const A = new Float64Array( [ 3, 2, 0, 5 ] );
	const B = new Float64Array( [ 6, 9, 10, 25 ] );
	dtrsm( 'right', 'lower', 'transpose', 'non-unit', 2, 2, 2.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	assert.ok( B[ 0 ] !== 6.0, 'B should be modified' );
});

// NDARRAY VALIDATION TESTS //

test( 'strided: throws TypeError for invalid side', function t() {
	const A = new Float64Array( 4 );
	const B = new Float64Array( 4 );
	assert.throws( function f() {
		strided( 'invalid', 'upper', 'no-transpose', 'non-unit', 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'strided: throws TypeError for invalid uplo', function t() {
	const A = new Float64Array( 4 );
	const B = new Float64Array( 4 );
	assert.throws( function f() {
		strided( 'left', 'invalid', 'no-transpose', 'non-unit', 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'strided: throws TypeError for invalid transa', function t() {
	const A = new Float64Array( 4 );
	const B = new Float64Array( 4 );
	assert.throws( function f() {
		strided( 'left', 'upper', 'invalid', 'non-unit', 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'strided: throws TypeError for invalid diag', function t() {
	const A = new Float64Array( 4 );
	const B = new Float64Array( 4 );
	assert.throws( function f() {
		strided( 'left', 'upper', 'no-transpose', 'invalid', 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'strided: throws RangeError for negative M', function t() {
	const A = new Float64Array( 4 );
	const B = new Float64Array( 4 );
	assert.throws( function f() {
		strided( 'left', 'upper', 'no-transpose', 'non-unit', -1, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'strided: throws RangeError for negative N', function t() {
	const A = new Float64Array( 4 );
	const B = new Float64Array( 4 );
	assert.throws( function f() {
		strided( 'left', 'upper', 'no-transpose', 'non-unit', 2, -1, 1.0, A, 1, 2, 0, B, 1, 2, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

/**
* Naive triangular solve by direct substitution (reference for the blocked kernel).
*
* @private
* @param {string} side - `'left'` or `'right'`
* @param {string} uplo - `'upper'` or `'lower'`
* @param {string} transa - `'no-transpose'` or `'transpose'`
* @param {string} diag - `'unit'` or `'non-unit'`
* @param {NonNegativeInteger} M - number of rows of B
* @param {NonNegativeInteger} N - number of columns of B
* @param {number} alpha - scalar multiplier
* @param {Float64Array} A - triangular matrix
* @param {integer} sa1 - stride of first dimension of A
* @param {integer} sa2 - stride of second dimension of A
* @param {Float64Array} B - input/output matrix (mutated)
* @param {integer} sb1 - stride of first dimension of B
* @param {integer} sb2 - stride of second dimension of B
* @returns {Float64Array} `B`
*/
function naiveTrsm( side, uplo, transa, diag, M, N, alpha, A, sa1, sa2, B, sb1, sb2 ) {
	let temp, ii, jj, k0, k1, i, j, k;

	const nounit = ( diag === 'non-unit' );

	// Effective strides so that op(A)[r][c] = A[ (r*ra1) + (c*ra2) ]:
	const ra1 = ( transa === 'no-transpose' ) ? sa1 : sa2;
	const ra2 = ( transa === 'no-transpose' ) ? sa2 : sa1;

	// Whether op(A) is effectively upper triangular:
	const eupper = ( transa === 'no-transpose' ) ? ( uplo === 'upper' ) : ( uplo !== 'upper' );

	if ( side === 'left' ) {
		// Solve op(A)*X = alpha*B (backward if upper, forward if lower):
		for ( ii = 0; ii < M; ii++ ) {
			i = ( eupper ) ? M - 1 - ii : ii;
			k0 = ( eupper ) ? i + 1 : 0;
			k1 = ( eupper ) ? M : i;
			for ( j = 0; j < N; j++ ) {
				temp = alpha * B[ ( i * sb1 ) + ( j * sb2 ) ];
				for ( k = k0; k < k1; k++ ) {
					temp -= A[ ( i * ra1 ) + ( k * ra2 ) ] * B[ ( k * sb1 ) + ( j * sb2 ) ]; // eslint-disable-line max-len
				}
				if ( nounit ) {
					temp /= A[ ( i * ra1 ) + ( i * ra2 ) ];
				}
				B[ ( i * sb1 ) + ( j * sb2 ) ] = temp;
			}
		}
		return B;
	}
	// Solve X*op(A) = alpha*B (columns forward if upper, backward if lower):
	for ( jj = 0; jj < N; jj++ ) {
		j = ( eupper ) ? jj : N - 1 - jj;
		k0 = ( eupper ) ? 0 : j + 1;
		k1 = ( eupper ) ? j : N;
		for ( i = 0; i < M; i++ ) {
			temp = alpha * B[ ( i * sb1 ) + ( j * sb2 ) ];
			for ( k = k0; k < k1; k++ ) {
				temp -= B[ ( i * sb1 ) + ( k * sb2 ) ] * A[ ( k * ra1 ) + ( j * ra2 ) ]; // eslint-disable-line max-len
			}
			if ( nounit ) {
				temp /= A[ ( j * ra1 ) + ( j * ra2 ) ];
			}
			B[ ( i * sb1 ) + ( j * sb2 ) ] = temp;
		}
	}
	return B;
}

test( 'strided: blocked kernel (4x4 tiles + remainder rows/cols) matches naive substitution', function t() {
	let expected, stored, transa, actual, diag, side, uplo, sa1, sa2, sb1, sb2;
	let tc, kk, M, N, A, B, i, j;

	const cases = [
		// [ side, uplo, transa, diag, M, N, layout ]
		[ 'left', 'upper', 'no-transpose', 'non-unit', 12, 12, 'col' ],
		[ 'left', 'lower', 'no-transpose', 'unit', 12, 12, 'row' ],
		[ 'left', 'upper', 'transpose', 'unit', 9, 7, 'col' ],
		[ 'left', 'lower', 'transpose', 'non-unit', 9, 7, 'row' ],
		[ 'right', 'upper', 'no-transpose', 'non-unit', 9, 7, 'col' ],
		[ 'right', 'lower', 'transpose', 'unit', 12, 12, 'row' ],
		[ 'right', 'upper', 'transpose', 'non-unit', 7, 9, 'col' ],
		[ 'right', 'lower', 'no-transpose', 'unit', 9, 7, 'col' ]
	];
	for ( tc = 0; tc < cases.length; tc++ ) {
		side = cases[ tc ][ 0 ];
		uplo = cases[ tc ][ 1 ];
		transa = cases[ tc ][ 2 ];
		diag = cases[ tc ][ 3 ];
		M = cases[ tc ][ 4 ];
		N = cases[ tc ][ 5 ];
		kk = ( side === 'left' ) ? M : N;
		sa1 = ( cases[ tc ][ 6 ] === 'col' ) ? 1 : kk;
		sa2 = ( cases[ tc ][ 6 ] === 'col' ) ? kk : 1;
		sb1 = ( cases[ tc ][ 6 ] === 'col' ) ? 1 : N;
		sb2 = ( cases[ tc ][ 6 ] === 'col' ) ? M : 1;

		// Well-conditioned triangular A; the unstored triangle (and the
		// diagonal when diag='unit') is poisoned so any forbidden read is
		// caught by the tolerance check:
		A = new Float64Array( kk * kk );
		for ( i = 0; i < kk; i++ ) {
			for ( j = 0; j < kk; j++ ) {
				stored = ( uplo === 'upper' ) ? ( j >= i ) : ( j <= i );
				if ( !stored ) {
					A[ ( i * sa1 ) + ( j * sa2 ) ] = 1.0e60;
				} else if ( i === j ) {
					A[ ( i * sa1 ) + ( j * sa2 ) ] = ( diag === 'unit' ) ? -3.0e60 : 1.5 + ( 0.05 * Math.cos( i ) ); // eslint-disable-line max-len
				} else {
					A[ ( i * sa1 ) + ( j * sa2 ) ] = 0.05 * Math.sin( ( i * 7.0 ) + ( j * 3.0 ) + 1.0 ); // eslint-disable-line max-len
				}
			}
		}
		B = new Float64Array( M * N );
		for ( i = 0; i < M * N; i++ ) {
			B[ i ] = Math.cos( ( 3.0 * i ) + 0.5 );
		}
		expected = naiveTrsm( side, uplo, transa, diag, M, N, 0.7, A, sa1, sa2, new Float64Array( B ), sb1, sb2 ); // eslint-disable-line max-len
		actual = strided( side, uplo, transa, diag, M, N, 0.7, A, sa1, sa2, 0, B, sb1, sb2, 0 ); // eslint-disable-line max-len
		assertArrayClose( actual, expected, 1.0e-10, 'case ' + tc + ' (' + side + ', ' + uplo + ', ' + transa + ', ' + diag + ', ' + cases[ tc ][ 6 ] + ')' ); // eslint-disable-line max-len
	}
});


// ZERO SKIPS (ticket 0156) //

// The reference skips an update whose multiplier is zero (`IF (B(K,J).NE.ZERO)`
// on the left with no transpose, `IF (A(K,J).NE.ZERO)` on the right). A call
// whose A holds an Inf or NaN (or a zero diagonal, or whose B holds one next to
// a zero in A) runs the reference order with those skips, so it must match the
// Fortran fixtures bit for bit, signed zeros included. The b_inf left cases run
// the tiled path, which keeps the reference's order (ticket 0133) except on
// (left, lower, transpose): those agree with the reference except in rounding.

const ZS_DIR = new URL( './fixtures/', import.meta.url );
const ZS_RE = /^(nonfinite|zero_diag|b_inf|alpha_inf)_(left|right)_(upper|lower)_([nt])_([nu])$/;
const ZS_CASES = readdirSync( ZS_DIR ).filter( function isCase( f ) {
	return ZS_RE.test( f.replace( /\.json$/, '' ) );
}).sort().map( function load( f ) {
	return JSON.parse( readFileSync( new URL( f, ZS_DIR ), 'utf8' ) );
});

// [ strideX1, strideX2, offsetX ] for a 5x5 matrix in a 27-element buffer:
const ZS_LAYOUTS = [
	[ 1, 5, 0 ],
	[ 5, 1, 0 ],
	[ -1, -5, 26 ],
	[ -5, 1, 22 ]
];

/**
* Returns the 5x5 A and B (column-major) of the Fortran zero-skip cases.
*
* @private
* @param {string} kind - case kind
* @returns {Object} matrices
*/
function zsMatrices( kind ) {
	const A = new Float64Array( 25 );
	const B = new Float64Array([
		0, -0, 0, 0, -0,
		1, -0, 0, 0, 0,
		-0, 2, 0, 1, 0,
		3, -1, 0.5, 2, -4,
		0, 0, -0, 0, 1
	]);
	const strict = [
		[ 0, 1, 0 ], [ 0, 2, 1.25 ], [ 0, 3, 1.5 ], [ 0, 4, -2 ],
		[ 1, 2, 0.25 ], [ 1, 3, 0 ], [ 1, 4, -0.75 ], [ 2, 3, 3 ],
		[ 2, 4, -0.5 ], [ 3, 4, 0 ]
	];
	let v;
	let k;
	for ( k = 0; k < strict.length; k++ ) {
		v = strict[ k ][ 2 ];
		if ( kind === 'nonfinite' && k === 1 ) {
			v = Infinity;
		} else if ( kind === 'nonfinite' && k === 6 ) {
			v = NaN;
		}
		A[ strict[ k ][ 0 ] + ( 5 * strict[ k ][ 1 ] ) ] = v;
		A[ strict[ k ][ 1 ] + ( 5 * strict[ k ][ 0 ] ) ] = v;
	}
	A[ 0 ] = 2;
	A[ 6 ] = ( kind === 'zero_diag' ) ? 0 : -1;
	A[ 12 ] = 4;
	A[ 18 ] = ( kind === 'zero_diag' ) ? 0 : 0.5;
	A[ 24 ] = -3;
	if ( kind === 'b_inf' ) {
		B[ 17 ] = Infinity;
	}
	return {
		'A': A,
		'B': B
	};
}

/**
* Copies a column-major 5x5 matrix into a NaN-poisoned 27-element buffer.
*
* @private
* @param {Float64Array} src - column-major source
* @param {Array} layout - strides and offset
* @param {Function} keep - predicate on (row, column): copy the entry, else poison it
* @returns {Float64Array} buffer
*/
function zsPlace( src, layout, keep ) {
	const out = new Float64Array( 27 ).fill( NaN );
	let i;
	let j;
	for ( j = 0; j < 5; j++ ) {
		for ( i = 0; i < 5; i++ ) {
			if ( keep( i, j ) ) {
				out[ layout[ 2 ] + ( i * layout[ 0 ] ) + ( j * layout[ 1 ] ) ] = src[ i + ( 5 * j ) ];
			}
		}
	}
	return out;
}

/**
* Asserts the tiled path's result: NaN and Inf where the reference has them, finite values to rounding.
*
* @private
* @param {Float64Array} actual - actual values
* @param {Array<string>} hex - expected bit patterns
* @param {string} msg - message
*/
function zsAssertClose( actual, hex, msg ) {
	let e;
	let i;
	for ( i = 0; i < hex.length; i++ ) {
		e = fromHex( hex[ i ] );
		if ( Number.isNaN( e ) || !Number.isFinite( e ) ) {
			assert.ok( Object.is( actual[ i ], e ), msg + '[' + i + ']: expected ' + e + ', got ' + actual[ i ] );
		} else {
			assert.ok( Math.abs( actual[ i ] - e ) <= 1.0e-14 * ( ( e === 0.0 ) ? 1.0 : Math.abs( e ) ), msg + '[' + i + ']: expected ' + e + ', got ' + actual[ i ] );
		}
	}
}

/**
* Returns the alpha of a Fortran zero-skip case.
*
* @private
* @param {string} kind - case kind
* @param {string} diag - diagonal type
* @returns {number} alpha
*/
function zsAlpha( kind, diag ) {
	if ( kind === 'alpha_inf' ) {
		return Infinity;
	}
	return ( diag === 'unit' ) ? -2.0 : 1.0;
}

test( 'dtrsm: zero skips with non-finite values match the reference (ticket 0156)', function t() {
	const flags = {
		'n': 'no-transpose',
		't': 'transpose'
	};
	let layout;
	let upper;
	let diag;
	let side;
	let out;
	let tc;
	let mt;
	let m;
	let A;
	let B;
	let M;
	let N;
	let i;
	let j;
	const failed = [];
	assert.ok( ZS_CASES.length >= 24, 'loaded the zero-skip fixtures' );
	for ( tc of ZS_CASES ) {
		m = ZS_RE.exec( tc.name );
		side = m[ 2 ];
		upper = ( m[ 3 ] === 'upper' );
		diag = ( m[ 5 ] === 'u' ) ? 'unit' : 'non-unit';
		M = ( side === 'left' ) ? 5 : 4;
		N = ( side === 'left' ) ? 4 : 5;
		mt = zsMatrices( m[ 1 ] );
		for ( layout of ZS_LAYOUTS ) {
			// Poison what the routine must not read: the other triangle, and the diagonal when unit.
			A = zsPlace( mt.A, layout, function keepA( r, c ) {
				if ( r === c ) {
					return diag === 'non-unit';
				}
				return ( upper ) ? ( r < c ) : ( r > c );
			});
			B = zsPlace( mt.B, layout, function keepB() {
				return true;
			});
			strided( side, m[ 3 ], flags[ m[ 4 ] ], diag, M, N, zsAlpha( m[ 1 ], diag ), A, layout[ 0 ], layout[ 1 ], layout[ 2 ], B, layout[ 0 ], layout[ 1 ], layout[ 2 ] ); // eslint-disable-line max-len
			out = new Float64Array( 25 );
			for ( j = 0; j < 5; j++ ) {
				for ( i = 0; i < 5; i++ ) {
					out[ i + ( 5 * j ) ] = B[ layout[ 2 ] + ( i * layout[ 0 ] ) + ( j * layout[ 1 ] ) ];
				}
			}
			try {
				if ( m[ 1 ] === 'b_inf' && side === 'left' && !upper && m[ 4 ] === 't' ) {
					zsAssertClose( out, tc.B, tc.name );
				} else {
					assertReference( out, tc.B, tc.name );
				}
			} catch ( err ) {
				failed.push( tc.name + ' (layout ' + layout.join( ',' ) + '): ' + err.message );
			}
		}
	}
	assert.deepStrictEqual( failed, [], 'every zero-skip case matches' );
});

const BIG_RE = /^big_(nonfinite|b_inf|nonfinite_n2|b_inf_n2|zero_last|zero_first|zero_corner|diag_inf)_(left|right)_(upper|lower)_([nt])_n$/;
const BIG_CASES = readdirSync( ZS_DIR ).filter( function isCase( f ) {
	return BIG_RE.test( f.replace( /\.json$/, '' ) );
}).sort().map( function load( f ) {
	return JSON.parse( readFileSync( new URL( f, ZS_DIR ), 'utf8' ) );
});

const ZERO_EDGE = {
	'zero_last': [ 15, 16 ],
	'zero_first': [ 0, 1 ],
	'zero_corner': [ 0, 16 ]
};

/**
* Returns the 17x17 A and B (column-major) of the Fortran order-17 zero-skip cases.
*
* @private
* @param {string} kind - case kind
* @returns {Object} matrices
*/
function bigMatrices( kind ) {
	const A = new Float64Array( 289 );
	const B = new Float64Array( 289 );
	let i;
	let j;
	for ( j = 1; j <= 17; j++ ) {
		for ( i = 1; i <= 17; i++ ) {
			if ( i === j ) {
				A[ i - 1 + ( 17 * ( j - 1 ) ) ] = 2 + ( i % 3 );
			} else if ( kind.startsWith( 'zero_' ) ) {
				A[ i - 1 + ( 17 * ( j - 1 ) ) ] = 1 / ( 4 * ( i + j ) );
			} else {
				A[ i - 1 + ( 17 * ( j - 1 ) ) ] = ( ( ( ( 3 * Math.min( i, j ) ) + ( 5 * Math.max( i, j ) ) ) % 7 ) - 3 ) / 16;
			}
			B[ i - 1 + ( 17 * ( j - 1 ) ) ] = ( ( i + ( 2 * j ) ) % 5 ) - 2;
		}
	}
	if ( kind === 'nonfinite' || kind === 'nonfinite_n2' ) {
		A[ 1 + ( 17 * 8 ) ] = Infinity;
		A[ 8 + ( 17 * 1 ) ] = Infinity;
		A[ 4 + ( 17 * 13 ) ] = NaN;
		A[ 13 + ( 17 * 4 ) ] = NaN;
	}
	for ( i = 0; i < 17; i++ ) {
		B[ i ] = ( i % 2 === 0 ) ? -0.0 : 0.0;
	}
	for ( i = 8; i < 17; i++ ) {
		B[ i + 17 ] = 0.0;
	}
	B[ 11 + 17 ] = -0.0;
	B[ 34 ] = 0.0;
	B[ 35 ] = -0.0;
	if ( kind === 'b_inf' || kind === 'b_inf_n2' ) {
		B[ 2 ] = Infinity;
	}
	if ( kind === 'diag_inf' ) {
		A[ 8 + ( 17 * 8 ) ] = Infinity;
		A[ 2 + ( 17 * 2 ) ] = -Infinity;
	}
	if ( kind.startsWith( 'zero_' ) ) {
		// One zero in A's strict triangle at (p,q)/(q,p), an Inf in row 0 of B's columns p and q:
		i = ZERO_EDGE[ kind ][ 0 ];
		j = ZERO_EDGE[ kind ][ 1 ];
		A[ i + ( 17 * j ) ] = 0.0;
		A[ j + ( 17 * i ) ] = 0.0;
		B[ 17 * i ] = Infinity;
		B[ 17 * j ] = Infinity;
	}
	return {
		'A': A,
		'B': B
	};
}

test( 'dtrsm: zero skips at order 17 match the reference (ticket 0156)', function t() {
	const flags = {
		'n': 'no-transpose',
		't': 'transpose'
	};
	const failed = [];
	let rowMajor;
	let side;
	let out;
	let tc;
	let mt;
	let sa;
	let m;
	let A;
	let B;
	let M;
	let N;
	let i;
	let j;
	assert.ok( BIG_CASES.length >= 16, 'loaded the order-17 zero-skip fixtures' );
	for ( tc of BIG_CASES ) {
		m = BIG_RE.exec( tc.name );
		side = m[ 2 ];
		M = ( side === 'left' ) ? 17 : 5;
		if ( side === 'left' ) {
			N = ( m[ 1 ].endsWith( '_n2' ) ) ? 2 : 5;
		} else {
			N = 17;
		}
		for ( rowMajor of [ false, true ] ) {
			mt = bigMatrices( m[ 1 ] );
			A = mt.A;
			B = mt.B;
			sa = ( rowMajor ) ? [ 17, 1 ] : [ 1, 17 ];
			if ( rowMajor ) {
				A = new Float64Array( 289 );
				B = new Float64Array( 289 );
				for ( j = 0; j < 17; j++ ) {
					for ( i = 0; i < 17; i++ ) {
						A[ ( i * 17 ) + j ] = mt.A[ i + ( 17 * j ) ];
						B[ ( i * 17 ) + j ] = mt.B[ i + ( 17 * j ) ];
					}
				}
			}
			strided( side, m[ 3 ], flags[ m[ 4 ] ], 'non-unit', M, N, 1.0, A, sa[ 0 ], sa[ 1 ], 0, B, sa[ 0 ], sa[ 1 ], 0 ); // eslint-disable-line max-len
			out = new Float64Array( 289 );
			for ( j = 0; j < 17; j++ ) {
				for ( i = 0; i < 17; i++ ) {
					out[ i + ( 17 * j ) ] = B[ ( i * sa[ 0 ] ) + ( j * sa[ 1 ] ) ];
				}
			}
			try {
				if ( m[ 1 ].startsWith( 'b_inf' ) && side === 'left' && m[ 3 ] === 'lower' && m[ 4 ] === 't' ) {
					zsAssertClose( out, tc.B, tc.name );
				} else {
					assertReference( out, tc.B, tc.name );
				}
			} catch ( err ) {
				failed.push( tc.name + ( ( rowMajor ) ? ' (row-major): ' : ' (column-major): ' ) + err.message );
			}
		}
	}
	assert.deepStrictEqual( failed, [], 'every order-17 zero-skip case matches' );
});

// ACCESS (ticket 0156) //

// The reference reads only the triangle of A selected by `uplo` (its diagonal
// only when non-unit), never writes A, and touches only the M-by-N entries of
// B. The non-finite scans and the saved first block must keep to the same
// entries, in every layout and on both the small (order < 16) and the
// save-and-verify (order >= 16) paths.

/**
* Wraps an array so that every access outside a set of indices is logged.
*
* @private
* @param {Float64Array} arr - array
* @param {Set} allowed - indices (as strings) that may be read
* @param {boolean} writable - whether allowed indices may be written
* @param {Array} log - list receiving the offending accesses
* @param {string} name - array name for the log
* @returns {Proxy} wrapped array
*/
function trackAccess( arr, allowed, writable, log, name ) {
	return new Proxy( arr, {
		'get': function get( target, key ) {
			if ( typeof key !== 'string' || !allowed.has( key ) ) {
				log.push( 'read ' + name + '[' + String( key ) + ']' );
			}
			return target[ key ];
		},
		'set': function set( target, key, value ) {
			if ( !writable || !allowed.has( key ) ) {
				log.push( 'write ' + name + '[' + String( key ) + ']' );
			}
			target[ key ] = value;
			return true;
		}
	});
}

/**
* Returns the strides, offset and buffer length of an R-by-C matrix in one of three layouts.
*
* @private
* @param {string} layout - `'col'` (padded), `'row'` or `'neg'` (negative strides)
* @param {PositiveInteger} R - rows
* @param {PositiveInteger} C - columns
* @returns {Array} `[ stride1, stride2, offset, length ]`
*/
function accessLayout( layout, R, C ) {
	if ( layout === 'col' ) {
		return [ 1, R + 2, 3, 3 + ( ( R + 2 ) * C ) + 2 ];
	}
	if ( layout === 'row' ) {
		return [ C, 1, 0, R * C ];
	}
	return [ -1, -( R + 1 ), ( R - 1 ) + ( ( R + 1 ) * ( C - 1 ) ) + 2, ( ( R + 1 ) * C ) + 3 ];
}

test( 'dtrsm: reads only the referenced triangle of A and the M-by-N entries of B (ticket 0156)', function t() {
	const failed = [];
	let allowedA;
	let allowedB;
	let layout;
	let trans;
	let upper;
	let kind;
	let side;
	let diag;
	let uplo;
	let sizes;
	let keep;
	let log;
	let la;
	let lb;
	let MM;
	let NN;
	let M;
	let N;
	let A;
	let B;
	let i;
	let j;
	for ( side of [ 'left', 'right' ] ) {
		for ( uplo of [ 'upper', 'lower' ] ) {
			for ( trans of [ 'no-transpose', 'transpose' ] ) {
				for ( diag of [ 'non-unit', 'unit' ] ) {
					for ( sizes of [ [ 5, 3 ], [ 17, 2 ], [ 17, 5 ] ] ) {
						for ( layout of [ 'col', 'row', 'neg' ] ) {
							for ( kind of [ 'zeros', 'b_inf', 'a_inf' ] ) {
								MM = sizes[ 0 ];
								NN = sizes[ 1 ];
								M = ( side === 'left' ) ? MM : NN;
								N = ( side === 'left' ) ? NN : MM;
								upper = ( uplo === 'upper' );
								la = accessLayout( layout, MM, MM );
								lb = accessLayout( layout, M, N );
								A = new Float64Array( la[ 3 ] ).fill( NaN );
								B = new Float64Array( lb[ 3 ] ).fill( NaN );
								allowedA = new Set();
								allowedB = new Set();
								for ( j = 0; j < MM; j++ ) {
									for ( i = 0; i < MM; i++ ) {
										if ( i === j ) {
											keep = ( diag === 'non-unit' );
											A[ la[ 2 ] + ( i * la[ 0 ] ) + ( j * la[ 1 ] ) ] = 2 + ( i % 3 );
										} else {
											keep = ( upper ) ? ( i < j ) : ( i > j );
											if ( keep ) {
												A[ la[ 2 ] + ( i * la[ 0 ] ) + ( j * la[ 1 ] ) ] = ( ( ( i + ( 2 * j ) ) % 3 ) === 0 ) ? 0.0 : ( ( ( i + j ) % 5 ) - 2 ) / 8;
											}
										}
										if ( keep ) {
											allowedA.add( String( la[ 2 ] + ( i * la[ 0 ] ) + ( j * la[ 1 ] ) ) );
										}
									}
								}
								if ( kind === 'a_inf' ) {
									i = ( upper ) ? 1 : MM - 1;
									j = ( upper ) ? MM - 1 : 1;
									A[ la[ 2 ] + ( i * la[ 0 ] ) + ( j * la[ 1 ] ) ] = Infinity;
								}
								for ( j = 0; j < N; j++ ) {
									for ( i = 0; i < M; i++ ) {
										B[ lb[ 2 ] + ( i * lb[ 0 ] ) + ( j * lb[ 1 ] ) ] = ( ( i + j ) % 4 ) - 1;
										allowedB.add( String( lb[ 2 ] + ( i * lb[ 0 ] ) + ( j * lb[ 1 ] ) ) );
									}
								}
								if ( kind === 'b_inf' ) {
									B[ lb[ 2 ] + ( ( M - 1 ) * lb[ 0 ] ) + ( ( N - 1 ) * lb[ 1 ] ) ] = Infinity;
								}
								log = [];
								strided( side, uplo, trans, diag, M, N, 2.0, trackAccess( A, allowedA, false, log, 'A' ), la[ 0 ], la[ 1 ], la[ 2 ], trackAccess( B, allowedB, true, log, 'B' ), lb[ 0 ], lb[ 1 ], lb[ 2 ] ); // eslint-disable-line max-len
								if ( log.length > 0 ) {
									failed.push( [ side, uplo, trans, diag, M, N, layout, kind ].join( ' ' ) + ': ' + log.slice( 0, 3 ).join( ', ' ) );
								}
							}
						}
					}
				}
			}
		}
	}
	assert.deepStrictEqual( failed, [], 'no access outside the referenced entries' );
});


// REFERENCE ORDER (ticket 0133) //

const RO_CASES = readdirSync( ZS_DIR ).filter( function isCase( f ) {
	return /^reforder_/.test( f );
}).sort().map( function load( f ) {
	return JSON.parse( readFileSync( new URL( f, ZS_DIR ), 'utf8' ) );
});

const RO_SIDE = {
	'L': 'left',
	'R': 'right'
};

const RO_UPLO = {
	'U': 'upper',
	'L': 'lower'
};

const RO_TRANS = {
	'N': 'no-transpose',
	'T': 'transpose'
};

/**
* Returns whether a reference-order fixture is on a branch that keeps the tile's order, (left, lower, transpose) or (right, lower, no-transpose).
*
* @private
* @param {Object} tc - fixture
* @returns {boolean} boolean
*/
function roOutward( tc ) {
	return ( tc.uplo === 'L' && ( tc.side === 'L' ) !== ( tc.transa === 'N' ) );
}

/**
* Fills an array from a seed like the Fortran fixture program's `fill`.
*
* ## Notes
*
* -   `zmode` 0: magnitudes 2^-12..2^12 mixed with near-cancelling +-(1 + k*2^-30); 1: as 0, with two in five values
*     +-0; 2: three in five values +-0, the rest +-1, +-2 or +-3; 3: two in five values +-0, one in five
*     +-(1, 2 or 3)*2^-1074, the rest +-1, +-2 or +-3.
*
* @private
* @param {NonNegativeInteger} n - number of values
* @param {Object} st - generator state (`st.seed` is updated)
* @param {integer} zmode - zero mode
* @returns {Float64Array} filled array
*/
function roFill( n, st, zmode ) {
	const out = new Float64Array( n );
	let s;
	let u;
	let k;
	for ( k = 0; k < n; k++ ) {
		s = ( st.seed * 16807 ) % 2147483647;
		st.seed = s;
		u = s / 2147483647.0;
		if ( ( zmode === 1 && Math.floor( s / 5 ) % 5 < 2 ) || ( zmode === 2 && Math.floor( s / 5 ) % 5 < 3 ) || ( zmode === 3 && Math.floor( s / 5 ) % 5 < 2 ) ) { // eslint-disable-line max-len
			out[ k ] = ( s % 2 === 0 ) ? 0.0 : -0.0;
			continue;
		}
		if ( zmode === 3 && Math.floor( s / 5 ) % 5 === 2 ) {
			// +-1, 2 or 3 times the least subnormal, 2^-1074:
			out[ k ] = ( 1 + ( Math.floor( s / 7 ) % 3 ) ) * Number.MIN_VALUE;
			if ( Math.floor( s / 3 ) % 2 === 1 ) {
				out[ k ] = -out[ k ];
			}
			continue;
		}
		if ( zmode >= 2 ) {
			out[ k ] = 1 + ( Math.floor( s / 7 ) % 3 );
			if ( Math.floor( s / 3 ) % 2 === 1 ) {
				out[ k ] = -out[ k ];
			}
			continue;
		}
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
* Returns the strides and offset of an `R`-by-`Cc` matrix in a named layout, and the storage length it needs.
*
* @private
* @param {string} layout - `'col'`, `'row'`, `'reversed'` (column-major, both dimensions reversed: negative strides), `'front'` (column-major after a matrix's worth of storage) or `'general'` (row stride 2, column stride `2R+3`, offset 1)
* @param {NonNegativeInteger} R - number of rows
* @param {NonNegativeInteger} Cc - number of columns
* @returns {Object} `{ s1, s2, off, len }`
*/
function roLayout( layout, R, Cc ) {
	if ( layout === 'col' ) {
		return { 's1': 1, 's2': R, 'off': 0, 'len': R * Cc };
	}
	if ( layout === 'row' ) {
		return { 's1': Cc, 's2': 1, 'off': 0, 'len': R * Cc };
	}
	if ( layout === 'reversed' ) {
		return { 's1': -1, 's2': -R, 'off': ( R * Cc ) - 1, 'len': R * Cc };
	}
	if ( layout === 'front' ) {
		return { 's1': 1, 's2': R, 'off': R * Cc, 'len': 2 * R * Cc };
	}
	return { 's1': 2, 's2': ( 2 * R ) + 3, 'off': 1, 'len': 2 + ( 2 * R ) + ( ( ( 2 * R ) + 3 ) * Cc ) };
}

/**
* Copies a logical column-major matrix (leading dimension `ld`) into storage of a layout; entries for which `keep` is false, and the padding, hold `pad`.
*
* @private
* @param {Float64Array} src - logical matrix
* @param {NonNegativeInteger} ld - leading dimension of `src`
* @param {NonNegativeInteger} R - number of rows
* @param {NonNegativeInteger} Cc - number of columns
* @param {Object} lay - layout from `roLayout`
* @param {Function} keep - `keep( i, j )` says whether entry `(i,j)` is stored
* @param {number} [pad=NaN] - value of the storage not stored
* @returns {Float64Array} storage
*/
function roEmbed( src, ld, R, Cc, lay, keep, pad ) {
	const out = new Float64Array( lay.len ).fill( ( pad === void 0 ) ? NaN : pad );
	let i;
	let j;
	for ( j = 0; j < Cc; j++ ) {
		for ( i = 0; i < R; i++ ) {
			if ( keep( i, j ) ) {
				out[ lay.off + ( i * lay.s1 ) + ( j * lay.s2 ) ] = src[ i + ( j * ld ) ];
			}
		}
	}
	return out;
}

/**
* Generates a reference-order fixture's logical inputs as the Fortran program does: `A` (column-major, leading dimension `tc.lda`) and `B` (column-major, leading dimension `M`).
*
* @private
* @param {Object} tc - fixture
* @returns {Object} `{ A0, B0, K }`
*/
function roInputs( tc ) {
	const st = {
		'seed': tc.seed
	};
	const K = ( tc.side === 'L' ) ? tc.M : tc.N;
	const A0 = roFill( tc.lda * K, st, tc.zmode );
	const B0 = roFill( tc.M * tc.N, st, tc.zmode );
	let p;
	let i;
	let j;
	for ( j = 0; j < K; j++ ) {
		for ( i = 0; i < tc.lda; i++ ) {
			p = i + ( j * tc.lda );
			if ( i === j ) {
				if ( tc.zmode === 2 ) {
					A0[ p ] = 1 + ( ( i + 1 ) % 2 );
				} else if ( tc.zmode === 3 ) {
					A0[ p ] = 1024 * ( 1 + ( ( i + 1 ) % 2 ) );
				} else {
					A0[ p ] = 8.0 + ( A0[ p ] * Math.pow( 2.0, -12 ) );
				}
				if ( ( i + 1 ) % 2 === 0 || ( i + 1 ) % 3 === 0 ) {
					A0[ p ] = -A0[ p ];
				}
			} else if ( tc.zmode < 2 ) {
				A0[ p ] *= Math.pow( 2.0, -10 );
			}
		}
	}
	if ( tc.A ) {
		assertSigned( A0, tc.A, tc.name + ': generated A' );
		assertSigned( B0, tc.B0, tc.name + ': generated B' );
	}
	return {
		'A0': A0,
		'B0': B0,
		'K': K
	};
}

/**
* Runs a reference-order fixture with `A` and `B` stored in a given layout and returns `B` as a logical column-major matrix.
*
* ## Notes
*
* -   `A`'s storage outside the referenced triangle (the other triangle, the diagonal when unit, and the padding) is
*     `padA`; the padding of `B` is `padB` and must come back unchanged.
*
* @private
* @param {Object} tc - fixture
* @param {string} layout - layout name (see `roLayout`)
* @param {number} [padA=NaN] - value of `A`'s storage outside the referenced triangle
* @param {Function} [fcn=strided] - kernel to run
* @param {number} [padB=NaN] - value of `B`'s padding
* @returns {Float64Array} `B`
*/
function roRun( tc, layout, padA, fcn, padB ) {
	const inp = roInputs( tc );
	const K = inp.K;
	const la = roLayout( layout, K, K );
	const lb = roLayout( layout, tc.M, tc.N );
	const out = new Float64Array( tc.M * tc.N );
	const inB = new Uint8Array( lb.len );
	const As = roEmbed( inp.A0, tc.lda, K, K, la, function keepA( r, c ) {
		if ( r === c ) {
			return tc.diag === 'N';
		}
		return ( tc.uplo === 'U' ) ? ( r < c ) : ( r > c );
	}, padA );
	const Bs = roEmbed( inp.B0, tc.M, tc.M, tc.N, lb, function keepB() {
		return true;
	}, padB );
	let p;
	let i;
	let j;
	( fcn || strided )( RO_SIDE[ tc.side ], RO_UPLO[ tc.uplo ], RO_TRANS[ tc.transa ], ( tc.diag === 'N' ) ? 'non-unit' : 'unit', tc.M, tc.N, fromHex( tc.alpha[ 0 ] ), As, la.s1, la.s2, la.off, Bs, lb.s1, lb.s2, lb.off ); // eslint-disable-line max-len
	for ( j = 0; j < tc.N; j++ ) {
		for ( i = 0; i < tc.M; i++ ) {
			p = lb.off + ( i * lb.s1 ) + ( j * lb.s2 );
			out[ i + ( j * tc.M ) ] = Bs[ p ];
			inB[ p ] = 1;
		}
	}
	for ( i = 0; i < Bs.length; i++ ) {
		if ( !inB[ i ] ) {
			assert.ok( Object.is( Bs[ i ], ( padB === void 0 ) ? NaN : padB ), tc.name + ' ' + layout + ': B storage outside the matrix, [' + i + ']' );
		}
	}
	return out;
}

/**
* Solves a reference-order fixture of a branch that keeps the tile's order, (L,lower,T) or (R,lower,N), in that order, as documented in the module Notes.
*
* ## Notes
*
* -   Both fold to `T*Y = alpha*B'` with `T(i,k) = A(k,i)` upper triangular, `Y = X` (left) or `X^T` (right), solved
*     from the last row up. Rows `i0` to `i0+3` (for `i0 = K-4` down to `K mod 4`) of each of the first `NN - NN mod 4`
*     columns: `c(r) = sum T(i0+r,l)*y(l)`, `l` ascending from `i0+4`, accumulated from zero; then, bottom row first,
*     `y(i0+r) = (alpha*b - c(r) - T(i0+r,i0+r+1)*y(i0+r+1) - ... - T(i0+r,i0+3)*y(i0+3)) / T(i0+r,i0+r)`. The top
*     `K mod 4` rows, and every row of the last `NN mod 4` columns, start from `alpha*b` and subtract `T(i,l)*y(l)` for
*     `l` ascending, as the reference does.
* -   On the right the division is a multiplication by the reciprocal of the diagonal, as in the reference.
*
* @private
* @param {Object} tc - fixture
* @returns {Float64Array} `X`, column-major
*/
function roTileOrder( tc ) {
	const inp = roInputs( tc );
	const left = ( tc.side === 'L' );
	const alpha = fromHex( tc.alpha[ 0 ] );
	const K = inp.K;
	const NN = ( left ) ? tc.N : tc.M;
	const nb = NN - ( NN % 4 );
	const rem = K % 4;
	const Y = new Float64Array( tc.M * tc.N );
	const c = [ 0.0, 0.0, 0.0, 0.0 ];
	let jj;
	let i0;
	let r;
	let i;
	let l;
	let x;

	function T( i, k ) {
		return inp.A0[ k + ( i * tc.lda ) ];
	}
	function yidx( i, j ) {
		return ( left ) ? i + ( j * tc.M ) : j + ( i * tc.M );
	}
	function solve( i, v ) {
		if ( tc.diag === 'U' ) {
			return v;
		}
		if ( left ) {
			return v / T( i, i );
		}
		return ( 1.0 / T( i, i ) ) * v;
	}
	function scalarRow( i, j ) {
		let t = alpha * inp.B0[ yidx( i, j ) ];
		for ( l = i + 1; l < K; l++ ) {
			t -= T( i, l ) * Y[ yidx( l, j ) ];
		}
		Y[ yidx( i, j ) ] = solve( i, t );
	}
	for ( jj = 0; jj < NN; jj++ ) {
		if ( jj >= nb ) {
			for ( i = K - 1; i >= 0; i-- ) {
				scalarRow( i, jj );
			}
			continue;
		}
		for ( i0 = K - 4; i0 >= rem; i0 -= 4 ) {
			for ( r = 0; r < 4; r++ ) {
				c[ r ] = 0.0;
				for ( l = i0 + 4; l < K; l++ ) {
					c[ r ] += T( i0 + r, l ) * Y[ yidx( l, jj ) ];
				}
			}
			for ( r = 3; r >= 0; r-- ) {
				x = ( alpha * inp.B0[ yidx( i0 + r, jj ) ] ) - c[ r ];
				for ( l = i0 + r + 1; l < i0 + 4; l++ ) {
					x -= T( i0 + r, l ) * Y[ yidx( l, jj ) ];
				}
				Y[ yidx( i0 + r, jj ) ] = solve( i0 + r, x );
			}
		}
		for ( i = rem - 1; i >= 0; i-- ) {
			scalarRow( i, jj );
		}
	}
	return Y;
}

/**
* Asserts doubles equal a fixture's bit patterns, the sign of a zero included, in both modes (no NaN expected).
*
* @private
* @param {Float64Array} actual - actual values
* @param {Array<string>} hex - expected bit patterns
* @param {string} msg - message
*/
function assertSigned( actual, hex, msg ) {
	let i;
	assert.equal( actual.length, hex.length, msg + ': length mismatch' );
	for ( i = 0; i < hex.length; i++ ) {
		assert.ok( Object.is( actual[ i ], fromHex( hex[ i ] ) ), msg + '[' + i + ']: expected ' + fromHex( hex[ i ] ) + ', got ' + actual[ i ] );
	}
}

/**
* Asserts that a result of a branch that keeps the tile's order has the reference's zeros, signs included, and is within a relative 1e-13 of the largest entry of the reference's elsewhere.
*
* @private
* @param {Float64Array} actual - result
* @param {Object} tc - fixture
* @param {string} msg - message
*/
function assertOutward( actual, tc, msg ) {
	let scale = 0.0;
	let e;
	let i;
	assert.equal( actual.length, tc.B.length, msg + ': length mismatch' );
	for ( i = 0; i < tc.B.length; i++ ) {
		scale = Math.max( scale, Math.abs( fromHex( tc.B[ i ] ) ) );
	}
	for ( i = 0; i < tc.B.length; i++ ) {
		e = fromHex( tc.B[ i ] );
		if ( e === 0.0 ) {
			assert.ok( Object.is( actual[ i ], e ), msg + '[' + i + ']: expected ' + ( Object.is( e, -0.0 ) ? '-0' : '+0' ) + ', got ' + actual[ i ] );
		} else {
			assert.ok( Math.abs( actual[ i ] - e ) <= 1.0e-13 * scale, msg + '[' + i + ']: expected ' + e + ', got ' + actual[ i ] );
		}
	}
}

/**
* Asserts that the reference-order fixtures selected by side and transpose give gfortran's bits in every layout.
*
* ## Notes
*
* -   (L,lower,T) and (R,lower,N) keep the tile's order (ticket 0133; README): their results must have the reference's
*     zeros, signs included, and be within a relative 1e-13 of the largest entry of the reference's elsewhere
*     (`assertOutward`); with no zero in the inputs, that order's bits (`roTileOrder`); and every layout must give the
*     column-major bits.
*
* @private
* @param {string} side - `'L'` or `'R'`
* @param {string} trans - `'N'` or `'T'`
* @param {Function} [fcn=strided] - kernel to run
*/
function roCheck( side, trans, fcn ) {
	const layouts = [ 'col', 'row', 'reversed', 'general' ];
	let count = 0;
	let base0;
	let out;
	let tc;
	let m;
	let i;
	for ( tc of RO_CASES ) {
		if ( tc.side !== side || tc.transa !== trans ) {
			continue;
		}
		count += 1;
		if ( !roOutward( tc ) ) {
			for ( m = 0; m < layouts.length; m++ ) {
				assertSigned( roRun( tc, layouts[ m ], NaN, fcn ), tc.B, tc.name + ' ' + layouts[ m ] );
			}
			continue;
		}
		base0 = roRun( tc, 'col', NaN, fcn );
		if ( tc.zmode === 0 ) {
			assertSigned( base0, Array.from( roTileOrder( tc ), toHex ), tc.name + ': the tile\'s order' );
		}
		assertOutward( base0, tc, tc.name );
		for ( m = 1; m < layouts.length; m++ ) {
			out = roRun( tc, layouts[ m ], NaN, fcn );
			for ( i = 0; i < out.length; i++ ) {
				assert.ok( Object.is( out[ i ], base0[ i ] ), tc.name + ' ' + layouts[ m ] + '[' + i + ']: same bits as column-major' );
			}
		}
	}
	assert.ok( count >= 20, 'loaded the reference-order fixtures' );
}

test( 'dtrsm: left, no-transpose matches reference BLAS bit for bit in every layout (ticket 0133)', function t() {
	roCheck( 'L', 'N' );
});

test( 'dtrsm: left, transpose matches reference BLAS bit for bit in every layout (ticket 0133)', function t() {
	roCheck( 'L', 'T' );
});

test( 'dtrsm: right, no-transpose matches reference BLAS bit for bit in every layout (ticket 0133)', function t() {
	roCheck( 'R', 'N' );
});

test( 'dtrsm: right, transpose matches reference BLAS bit for bit in every layout (ticket 0133)', function t() {
	roCheck( 'R', 'T' );
});

test( 'dtrsm: with exact zeros in A and B, the signs of zero results are the reference\'s on every branch (its skips of a zero multiplier, its order)', function t() {
	const branches = {};
	let count = 0;
	let zeros;
	let tc;
	let m;
	let i;
	for ( tc of RO_CASES ) {
		if ( tc.zmode === 0 ) {
			continue;
		}
		count += 1;
		zeros = 0;
		for ( i = 0; i < tc.B.length; i++ ) {
			if ( fromHex( tc.B[ i ] ) === 0.0 ) {
				zeros += 1;
			}
		}
		if ( zeros > 0 ) {
			branches[ tc.side + tc.uplo + tc.transa + tc.diag ] = true;
		}
		for ( m of [ 'col', 'row', 'reversed', 'general' ] ) {
			if ( roOutward( tc ) ) {
				assertOutward( roRun( tc, m ), tc, tc.name + ' ' + m );
			} else {
				assertSigned( roRun( tc, m ), tc.B, tc.name + ' ' + m );
			}
		}
	}
	assert.ok( count >= 32, 'loaded the zero fixtures' );
	assert.equal( Object.keys( branches ).length, 16, 'every branch has zero results' );
});

test( 'dtrsm: a solved entry that underflows to zero in the division is not skipped, as in the reference (left, no transpose)', function t() {
	let count = 0;
	let tc;
	let m;
	for ( tc of RO_CASES ) {
		if ( tc.zmode !== 3 ) {
			continue;
		}
		count += 1;
		for ( m of [ 'col', 'row', 'reversed', 'general' ] ) {
			if ( roOutward( tc ) ) {
				assertOutward( roRun( tc, m ), tc, tc.name + ' ' + m );
			} else {
				assertSigned( roRun( tc, m ), tc.B, tc.name + ' ' + m );
			}
		}
	}
	assert.ok( count >= 24, 'loaded the tiny fixtures' );
});

test( 'dtrsm: with finite storage before and around A, reads only A\'s triangle (offsetA, reversed lower triangle)', function t() {
	let count = 0;
	let tc;
	for ( tc of RO_CASES ) {
		if ( tc.zmode !== 0 || roOutward( tc ) ) {
			continue;
		}
		count += 1;
		assertSigned( roRun( tc, 'front', 0.5 ), tc.B, tc.name + ' front' );
	}
	assert.ok( count >= 30, 'loaded the reference-order fixtures' );
});

test( 'dtrsm: with finite storage around B, writes only B\'s M-by-N entries', function t() {
	let count = 0;
	let tc;
	for ( tc of RO_CASES ) {
		count += 1;
		roRun( tc, 'general', NaN, strided, 0.25 );
		roRun( tc, 'front', NaN, strided, -0.5 );
	}
	assert.ok( count >= 60, 'loaded the reference-order fixtures' );
});

test( 'dtrsm: alpha=0 zeros B and writes nothing outside it', function t() {
	const A = new Float64Array( [ 2, 0, 3, 4 ] );
	const B = new Float64Array( 12 ).fill( 7.0 );
	const inB = [ 1, 2, 4, 5 ];
	let i;
	strided( 'left', 'upper', 'no-transpose', 'non-unit', 2, 2, 0.0, A, 1, 2, 0, B, 1, 3, 1 );
	for ( i = 0; i < B.length; i++ ) {
		if ( inB.indexOf( i ) >= 0 ) {
			assert.ok( Object.is( B[ i ], 0.0 ), 'B[' + i + '] is +0' );
		} else {
			assert.equal( B[ i ], 7.0, 'storage outside B, [' + i + ']' );
		}
	}
});

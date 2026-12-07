/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dsyr2 from './../lib/strided.js';
import { assertReference } from '../../../../test/harness/exact.js';
const strided = dsyr2;

// FIXTURES //

import upper_basic from './fixtures/upper_basic.json' with { type: 'json' };
import lower_basic from './fixtures/lower_basic.json' with { type: 'json' };
import upper_alpha from './fixtures/upper_alpha.json' with { type: 'json' };
import lower_alpha from './fixtures/lower_alpha.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import upper_stride from './fixtures/upper_stride.json' with { type: 'json' };
import lower_stride from './fixtures/lower_stride.json' with { type: 'json' };
import upper_4x4 from './fixtures/upper_4x4.json' with { type: 'json' };
import lower_4x4 from './fixtures/lower_4x4.json' with { type: 'json' };
import upper_zeros from './fixtures/upper_zeros.json' with { type: 'json' };
import zeroSkipUpperInf from './fixtures/zero_skip_upper_inf.json' with { type: 'json' };
import zeroSkipUpperNan from './fixtures/zero_skip_upper_nan.json' with { type: 'json' };
import zeroSkipUpperSignedZero from './fixtures/zero_skip_upper_signed_zero.json' with { type: 'json' };
import zeroSkipLowerInf from './fixtures/zero_skip_lower_inf.json' with { type: 'json' };
import zeroSkipLowerNan from './fixtures/zero_skip_lower_nan.json' with { type: 'json' };
import zeroSkipLowerSignedZero from './fixtures/zero_skip_lower_signed_zero.json' with { type: 'json' };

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

test( 'dsyr2: upper_basic', function t() {
	const tc = upper_basic;

	// A = [1 2 3; 2 5 6; 3 6 9] (column-major), x = [1,2,3], y = [4,5,6]
	const A = new Float64Array( [ 1, 2, 3, 2, 5, 6, 3, 6, 9 ] );
	const x = new Float64Array( [ 1, 2, 3 ] );
	const y = new Float64Array( [ 4, 5, 6 ] );
	dsyr2( 'upper', 3, 1.0, x, 1, 0, y, 1, 0, A, 1, 3, 0 );
	assertArrayClose( A, tc.A, 1e-14, 'A' );
});

test( 'dsyr2: lower_basic', function t() {
	const tc = lower_basic;
	const A = new Float64Array( [ 1, 2, 3, 2, 5, 6, 3, 6, 9 ] );
	const x = new Float64Array( [ 1, 2, 3 ] );
	const y = new Float64Array( [ 4, 5, 6 ] );
	dsyr2( 'lower', 3, 1.0, x, 1, 0, y, 1, 0, A, 1, 3, 0 );
	assertArrayClose( A, tc.A, 1e-14, 'A' );
});

test( 'dsyr2: upper_alpha', function t() {
	const tc = upper_alpha;

	// Upper triangular only: A = [1 2 3; 0 5 6; 0 0 9]
	const A = new Float64Array( [ 1, 0, 0, 2, 5, 0, 3, 6, 9 ] );
	const x = new Float64Array( [ 1, 2, 3 ] );
	const y = new Float64Array( [ 0.5, 1.5, 2.5 ] );
	dsyr2( 'upper', 3, 2.5, x, 1, 0, y, 1, 0, A, 1, 3, 0 );
	assertArrayClose( A, tc.A, 1e-14, 'A' );
});

test( 'dsyr2: lower_alpha', function t() {
	const tc = lower_alpha;

	// Lower triangular only: A = [1 0 0; 2 5 0; 3 6 9]
	const A = new Float64Array( [ 1, 2, 3, 0, 5, 6, 0, 0, 9 ] );
	const x = new Float64Array( [ 2, 3, 4 ] );
	const y = new Float64Array( [ 1, -1, 2 ] );
	dsyr2( 'lower', 3, 0.5, x, 1, 0, y, 1, 0, A, 1, 3, 0 );
	assertArrayClose( A, tc.A, 1e-14, 'A' );
});

test( 'dsyr2: n_zero', function t() {
	const tc = n_zero;
	const A = new Float64Array( [ 99 ] );
	const x = new Float64Array( [ 1 ] );
	const y = new Float64Array( [ 1 ] );
	dsyr2( 'upper', 0, 1.0, x, 1, 0, y, 1, 0, A, 1, 1, 0 );
	assertArrayClose( A, tc.A, 1e-14, 'A' );
});

test( 'dsyr2: alpha_zero', function t() {
	const tc = alpha_zero;
	const A = new Float64Array( [ 99, 0, 0, 0, 0, 0, 0, 0, 0 ] );
	const x = new Float64Array( [ 1, 2, 3 ] );
	const y = new Float64Array( [ 4, 5, 6 ] );
	dsyr2( 'upper', 3, 0.0, x, 1, 0, y, 1, 0, A, 1, 3, 0 );
	assertClose( A[ 0 ], tc.A[ 0 ], 1e-14, 'A[0]' );
});

test( 'dsyr2: n_one', function t() {
	const tc = n_one;
	const A = new Float64Array( [ 5 ] );
	const x = new Float64Array( [ 3 ] );
	const y = new Float64Array( [ 2 ] );
	dsyr2( 'upper', 1, 1.0, x, 1, 0, y, 1, 0, A, 1, 1, 0 );
	assertArrayClose( A, tc.A, 1e-14, 'A' );
});

test( 'dsyr2: upper_stride', function t() {
	const tc = upper_stride;

	// A upper tri: [1 2 3; 0 5 6; 0 0 9], incx=2, incy=2
	const A = new Float64Array( [ 1, 0, 0, 2, 5, 0, 3, 6, 9 ] );
	const x = new Float64Array( [ 1, 0, 2, 0, 3 ] );
	const y = new Float64Array( [ 4, 0, 5, 0, 6 ] );
	dsyr2( 'upper', 3, 1.0, x, 2, 0, y, 2, 0, A, 1, 3, 0 );
	assertArrayClose( A, tc.A, 1e-14, 'A' );
});

test( 'dsyr2: lower_stride', function t() {
	const tc = lower_stride;

	// A lower tri: [1 0 0; 2 5 0; 3 6 9], incx=2, incy=3
	const A = new Float64Array( [ 1, 2, 3, 0, 5, 6, 0, 0, 9 ] );
	const x = new Float64Array( [ 1, 0, 2, 0, 3 ] );
	const y = new Float64Array( [ 4, 0, 0, 5, 0, 0, 6 ] );
	dsyr2( 'lower', 3, 1.0, x, 2, 0, y, 3, 0, A, 1, 3, 0 );
	assertArrayClose( A, tc.A, 1e-14, 'A' );
});

test( 'dsyr2: upper_4x4', function t() {
	const tc = upper_4x4;

	// 4x4 upper: column-major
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
	const x = new Float64Array( [ 1, -1, 2, -2 ] );
	const y = new Float64Array( [ 3, 0.5, -1, 1.5 ] );
	dsyr2( 'upper', 4, 1.0, x, 1, 0, y, 1, 0, A, 1, 4, 0 );
	assertArrayClose( A, tc.A, 1e-14, 'A' );
});

test( 'dsyr2: lower_4x4', function t() {
	const tc = lower_4x4;

	// 4x4 lower: column-major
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
	const x = new Float64Array( [ 1, -1, 2, -2 ] );
	const y = new Float64Array( [ 3, 0.5, -1, 1.5 ] );
	dsyr2( 'lower', 4, 1.0, x, 1, 0, y, 1, 0, A, 1, 4, 0 );
	assertArrayClose( A, tc.A, 1e-14, 'A' );
});

test( 'dsyr2: upper_zeros (skip when x[j]==0 && y[j]==0)', function t() {
	const tc = upper_zeros;

	// x = [0, 2, 0], y = [0, 5, 0] — columns 0 and 2 should be skipped
	const A = new Float64Array( [ 1, 0, 0, 2, 5, 0, 3, 6, 9 ] );
	const x = new Float64Array( [ 0, 2, 0 ] );
	const y = new Float64Array( [ 0, 5, 0 ] );
	dsyr2( 'upper', 3, 1.0, x, 1, 0, y, 1, 0, A, 1, 3, 0 );
	assertArrayClose( A, tc.A, 1e-14, 'A' );
});

test( 'dsyr2: returns A', function t() {

	const A = new Float64Array( [ 1, 0, 0, 1 ] );
	const x = new Float64Array( [ 1, 2 ] );
	const y = new Float64Array( [ 3, 4 ] );
	const result = dsyr2( 'upper', 2, 1.0, x, 1, 0, y, 1, 0, A, 1, 2, 0 );
	assert.equal( result, A );
});

test( 'dsyr2: offset support', function t() {
	// Use offsetX=1, offsetY=2 to skip leading elements
	const A = new Float64Array( [ 5 ] );
	const x = new Float64Array( [ 999, 3 ] );
	const y = new Float64Array( [ 999, 999, 2 ] );
	dsyr2( 'upper', 1, 1.0, x, 1, 1, y, 1, 2, A, 1, 1, 0 );

	// A[0] = 5 + 1*(3*2 + 2*3) = 5 + 12 = 17
	assertClose( A[ 0 ], 17.0, 1e-14, 'A[0]' );
});

test( 'dsyr2: offsetA support', function t() {
	// Matrix stored with offset into a larger buffer
	const A = new Float64Array( [ 999, 999, 1, 0, 0, 1 ] );
	const x = new Float64Array( [ 1, 2 ] );
	const y = new Float64Array( [ 3, 4 ] );
	dsyr2( 'lower', 2, 1.0, x, 1, 0, y, 1, 0, A, 1, 2, 2 );

	// A(0,0) += 1*3 + 3*1 = 6 → 1+6 = 7

	// A(1,0) += 2*3 + 4*1 = 10 → 0+10 = 10

	// A(1,1) += 2*4 + 4*2 = 16 → 1+16 = 17
	assertClose( A[ 2 ], 7.0, 1e-14, 'A(0,0)' );
	assertClose( A[ 3 ], 10.0, 1e-14, 'A(1,0)' );
	assertClose( A[ 5 ], 17.0, 1e-14, 'A(1,1)' );
});

// strided validation tests

test( 'dsyr2: strided throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		strided( 'invalid', 2, 1.0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 4 ), 1, 2, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'dsyr2: strided throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		strided( 'upper', -1, 1.0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 4 ), 1, 2, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'dsyr2: strided throws RangeError for zero strideX', function t() {
	assert.throws( function throws() {
		strided( 'upper', 2, 1.0, new Float64Array( 2 ), 0, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 4 ), 1, 2, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'dsyr2: strided throws RangeError for zero strideY', function t() {
	assert.throws( function throws() {
		strided( 'upper', 2, 1.0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 0, 0, new Float64Array( 4 ), 1, 2, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

// The blocked kernel normalizes storage via the symmetry identity and blocks
// four columns per pass, so both traversals are reached by varying uplo and
// layout. N=9 exercises the four-wide main loop, the diagonal corner, and the
// scalar remainder. The check also asserts the untouched triangle is intact.

/**
* Computes a reference symmetric rank-2 update with plain loops.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {number} alpha - scalar
* @param {Float64Array} x - first vector
* @param {Float64Array} y - second vector
* @param {Float64Array} A - matrix to update (copied, not mutated)
* @param {integer} sa1 - stride of the first dimension of A
* @param {integer} sa2 - stride of the second dimension of A
* @returns {Float64Array} updated copy of A
*/
function naiveSyr2( uplo, N, alpha, x, y, A, sa1, sa2 ) { // eslint-disable-line max-params
	const out = new Float64Array( A );
	let store, i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			store = ( uplo === 'upper' ) ? ( i <= j ) : ( i >= j );
			if ( store ) {
				out[ ( i * sa1 ) + ( j * sa2 ) ] += ( x[ i ] * ( alpha * y[ j ] ) ) + ( y[ i ] * ( alpha * x[ j ] ) ); // eslint-disable-line max-len
			}
		}
	}
	return out;
}

test( 'dsyr2: blocked paths, both uplo x layout, corner + remainder', function t() {
	let expected, layout, uplo, msg, sa1, sa2, A, x, y, i, u, w;
	const N = 9;
	const uplos = [ 'upper', 'lower' ];
	const layouts = [ 'col', 'row' ];

	for ( u = 0; u < uplos.length; u++ ) {
		for ( w = 0; w < layouts.length; w++ ) {
			uplo = uplos[ u ];
			layout = layouts[ w ];
			sa1 = ( layout === 'col' ) ? 1 : N;
			sa2 = ( layout === 'col' ) ? N : 1;

			A = new Float64Array( N * N );
			for ( i = 0; i < N * N; i++ ) {
				A[ i ] = 0.5 * Math.sin( i + 1.0 );
			}
			x = new Float64Array( N );
			y = new Float64Array( N );
			for ( i = 0; i < N; i++ ) {
				x[ i ] = Math.cos( i + 0.5 );
				y[ i ] = Math.sin( i + 0.25 );
			}
			// Exercises the reference guard that skips a column when both
			// x[j] and y[j] are zero:
			x[ 2 ] = 0.0;
			y[ 2 ] = 0.0;

			expected = naiveSyr2( uplo, N, 0.7, x, y, A, sa1, sa2 );
			strided( uplo, N, 0.7, x, 1, 0, y, 1, 0, A, sa1, sa2, 0 );
			msg = uplo + '/' + layout;

			// Elementwise over the FULL storage, so the untouched triangle is
			// also verified to be unmodified:
			for ( i = 0; i < N * N; i++ ) {
				assert.ok( Math.abs( A[ i ] - expected[ i ] ) <= 1.0e-13 * ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) ), msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + A[ i ] ); // eslint-disable-line max-len
			}
		}
	}
});

test( 'dsyr2: zero-guard patterns exercise fast and guarded block paths', function t() {
	let expected, layout, zerosX, zerosY, uplo, msg, sa1, sa2, A, x, y, i, k, u;
	let w, p;
	const N = 9;
	const uplos = [ 'upper', 'lower' ];
	const layouts = [ 'col', 'row' ];

	// The kernel takes a fast path only when every (x[j], y[j]) pair in a
	// four-column block is not both-zero, and otherwise falls back to
	// per-column guards. These patterns drive each guard operand to both
	// outcomes: x nonzero (short-circuit), x zero with y nonzero, and both
	// zero — inside a whole block, in part of a block, and in the remainder.
	const patterns = [
		{ 'x': [], 'y': [], 'label': 'all-nonzero' },
		{ 'x': [ 0, 1, 2, 3 ], 'y': [], 'label': 'x-zero-block' },
		{ 'x': [ 0 ], 'y': [ 0 ], 'label': 'both-zero-at-0' },
		{ 'x': [ 3 ], 'y': [ 3 ], 'label': 'both-zero-at-3' },
		{ 'x': [ 0, 1, 2, 3 ], 'y': [ 0, 1, 2, 3 ], 'label': 'both-zero-block' },
		{ 'x': [ 8 ], 'y': [ 8 ], 'label': 'both-zero-remainder' }
	];

	for ( u = 0; u < uplos.length; u++ ) {
		for ( w = 0; w < layouts.length; w++ ) {
			for ( p = 0; p < patterns.length; p++ ) {
				uplo = uplos[ u ];
				layout = layouts[ w ];
				zerosX = patterns[ p ].x;
				zerosY = patterns[ p ].y;
				sa1 = ( layout === 'col' ) ? 1 : N;
				sa2 = ( layout === 'col' ) ? N : 1;

				A = new Float64Array( N * N );
				for ( i = 0; i < N * N; i++ ) {
					A[ i ] = 0.5 * Math.sin( i + 1.0 );
				}
				x = new Float64Array( N );
				y = new Float64Array( N );
				for ( i = 0; i < N; i++ ) {
					x[ i ] = Math.cos( i + 0.5 );
					y[ i ] = Math.sin( i + 0.25 );
				}
				for ( k = 0; k < zerosX.length; k++ ) {
					x[ zerosX[ k ] ] = 0.0;
				}
				for ( k = 0; k < zerosY.length; k++ ) {
					y[ zerosY[ k ] ] = 0.0;
				}

				expected = naiveSyr2( uplo, N, 0.7, x, y, A, sa1, sa2 );
				strided( uplo, N, 0.7, x, 1, 0, y, 1, 0, A, sa1, sa2, 0 );
				msg = uplo + '/' + layout + '/' + patterns[ p ].label;
				for ( i = 0; i < N * N; i++ ) {
					assert.ok( Math.abs( A[ i ] - expected[ i ] ) <= 1.0e-13 * ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) ), msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + A[ i ] ); // eslint-disable-line max-len
				}
			}
		}
	}
});

// ZERO-SKIP CASES (ticket 0156) //

/**
* Returns a copy of a 6-by-6 matrix (`w` doubles per element) with its storage transposed.
*
* @private
* @param {Float64Array} A - matrix
* @param {integer} w - doubles per element
* @returns {Float64Array} transposed copy
*/
function zeroSkipTranspose( A, w ) {
	const out = new Float64Array( A.length );
	let i;
	let j;
	let k;
	for ( j = 0; j < 6; j++ ) {
		for ( i = 0; i < 6; i++ ) {
			for ( k = 0; k < w; k++ ) {
				out[ ( ( ( i * 6 ) + j ) * w ) + k ] = A[ ( ( i + ( j * 6 ) ) * w ) + k ];
			}
		}
	}
	return out;
}

/**
* Returns the inputs of a zero-skip case (as in `test/fortran/test_dsyr2.f90`, `zs_dsyr2`).
*
* @private
* @param {string} kind - `inf`, `nan` or `signed_zero`
* @returns {Object} `A` (column-major), `x`, `y`
*/
function zeroSkipInputs( kind ) {
	const A = new Float64Array( 36 );
	const x = new Float64Array( [ 1, 0, 3, -4, 0, 6 ] );
	const y = new Float64Array( [ 2, 0, -1, 3, 0, 5 ] );
	let k;
	for ( k = 0; k < 36; k++ ) {
		A[ k ] = 0.5 * ( k + 1 );
	}
	if ( kind === 'inf' ) {
		x[ 2 ] = Infinity;
	} else if ( kind === 'nan' ) {
		y[ 2 ] = NaN;
	} else {
		A.fill( -0.0 );
		x[ 4 ] = -0.0;
		y[ 1 ] = -0.0;
	}
	return { 'A': A, 'x': x, 'y': y };
}

test( 'dsyr2: x(j) = y(j) = 0 skips column j as in the reference (upper): inf (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'inf' );
	A = v.A;
	dsyr2( 'upper', 6, 2.0, v.x, 1, 0, v.y, 1, 0, A, 1, 6, 0 );
	assertReference( A, zeroSkipUpperInf.A, 'column-major' );
	v = zeroSkipInputs( 'inf' );
	A = zeroSkipTranspose( v.A, 1 );
	dsyr2( 'upper', 6, 2.0, v.x, 1, 0, v.y, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( A, 1 ), zeroSkipUpperInf.A, 'row-major' );
});

test( 'dsyr2: x(j) = y(j) = 0 skips column j as in the reference (upper): nan (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'nan' );
	A = v.A;
	dsyr2( 'upper', 6, 2.0, v.x, 1, 0, v.y, 1, 0, A, 1, 6, 0 );
	assertReference( A, zeroSkipUpperNan.A, 'column-major' );
	v = zeroSkipInputs( 'nan' );
	A = zeroSkipTranspose( v.A, 1 );
	dsyr2( 'upper', 6, 2.0, v.x, 1, 0, v.y, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( A, 1 ), zeroSkipUpperNan.A, 'row-major' );
});

test( 'dsyr2: x(j) = y(j) = 0 skips column j as in the reference (upper): signed_zero (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'signed_zero' );
	A = v.A;
	dsyr2( 'upper', 6, 2.0, v.x, 1, 0, v.y, 1, 0, A, 1, 6, 0 );
	assertReference( A, zeroSkipUpperSignedZero.A, 'column-major' );
	v = zeroSkipInputs( 'signed_zero' );
	A = zeroSkipTranspose( v.A, 1 );
	dsyr2( 'upper', 6, 2.0, v.x, 1, 0, v.y, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( A, 1 ), zeroSkipUpperSignedZero.A, 'row-major' );
});

test( 'dsyr2: x(j) = y(j) = 0 skips column j as in the reference (lower): inf (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'inf' );
	A = v.A;
	dsyr2( 'lower', 6, 2.0, v.x, 1, 0, v.y, 1, 0, A, 1, 6, 0 );
	assertReference( A, zeroSkipLowerInf.A, 'column-major' );
	v = zeroSkipInputs( 'inf' );
	A = zeroSkipTranspose( v.A, 1 );
	dsyr2( 'lower', 6, 2.0, v.x, 1, 0, v.y, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( A, 1 ), zeroSkipLowerInf.A, 'row-major' );
});

test( 'dsyr2: x(j) = y(j) = 0 skips column j as in the reference (lower): nan (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'nan' );
	A = v.A;
	dsyr2( 'lower', 6, 2.0, v.x, 1, 0, v.y, 1, 0, A, 1, 6, 0 );
	assertReference( A, zeroSkipLowerNan.A, 'column-major' );
	v = zeroSkipInputs( 'nan' );
	A = zeroSkipTranspose( v.A, 1 );
	dsyr2( 'lower', 6, 2.0, v.x, 1, 0, v.y, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( A, 1 ), zeroSkipLowerNan.A, 'row-major' );
});

test( 'dsyr2: x(j) = y(j) = 0 skips column j as in the reference (lower): signed_zero (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'signed_zero' );
	A = v.A;
	dsyr2( 'lower', 6, 2.0, v.x, 1, 0, v.y, 1, 0, A, 1, 6, 0 );
	assertReference( A, zeroSkipLowerSignedZero.A, 'column-major' );
	v = zeroSkipInputs( 'signed_zero' );
	A = zeroSkipTranspose( v.A, 1 );
	dsyr2( 'lower', 6, 2.0, v.x, 1, 0, v.y, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( A, 1 ), zeroSkipLowerSignedZero.A, 'row-major' );
});

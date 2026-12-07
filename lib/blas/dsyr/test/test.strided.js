/* eslint-disable no-restricted-syntax */

import test from 'node:test';
import assert from 'node:assert/strict';
import dsyr from './../lib/index.js';
import strided from './../lib/strided.js';
import { assertReference } from '../../../../test/harness/exact.js';
import zeroSkipUpperInf from './fixtures/zero_skip_upper_inf.json' with { type: 'json' };
import zeroSkipUpperNan from './fixtures/zero_skip_upper_nan.json' with { type: 'json' };
import zeroSkipUpperSignedZero from './fixtures/zero_skip_upper_signed_zero.json' with { type: 'json' };
import zeroSkipLowerInf from './fixtures/zero_skip_lower_inf.json' with { type: 'json' };
import zeroSkipLowerNan from './fixtures/zero_skip_lower_nan.json' with { type: 'json' };
import zeroSkipLowerSignedZero from './fixtures/zero_skip_lower_signed_zero.json' with { type: 'json' };

test( 'dsyr: main export is a function', function t() {
	assert.strictEqual( typeof dsyr, 'function' );
});

test( 'dsyr: attached to the main export is an `strided` method', function t() {
	assert.strictEqual( typeof dsyr.strided, 'function' );
});

test( 'dsyr: upper triangle, basic 3x3 (alpha=1, x=[1,2,3])', function t() {

	const A = new Float64Array([ 1, 0, 0, 0, 1, 0, 0, 0, 1 ]);
	const x = new Float64Array([ 1, 2, 3 ]);
	const expected = new Float64Array([ 2, 0, 0, 2, 5, 0, 3, 6, 10 ]);
	const out = dsyr.strided( 'upper', 3, 1.0, x, 1, 0, A, 1, 3, 0 );
	assert.strictEqual( out, A, 'returns A' );
	assert.deepStrictEqual( A, expected );
});

test( 'dsyr: lower triangle, basic 3x3 (alpha=1, x=[1,2,3])', function t() {
	// Lower: A[0,0]+=1, A[1,0]+=2, A[2,0]+=3, A[1,1]+=4, A[2,1]+=6, A[2,2]+=9
	const expected = new Float64Array([ 2, 2, 3, 0, 5, 6, 0, 0, 10 ]);
	const A = new Float64Array([ 1, 0, 0, 0, 1, 0, 0, 0, 1 ]);
	const x = new Float64Array([ 1, 2, 3 ]);

	dsyr.strided( 'lower', 3, 1.0, x, 1, 0, A, 1, 3, 0 );
	assert.deepStrictEqual( A, expected );
});

test( 'dsyr: N=0 quick return', function t() {
	const A = new Float64Array([ 99 ]);
	dsyr.strided( 'upper', 0, 1.0, new Float64Array([ 5 ]), 1, 0, A, 1, 1, 0 );
	assert.strictEqual( A[ 0 ], 99, 'A unchanged' );
});

test( 'dsyr: alpha=0 quick return', function t() {
	const expected = new Float64Array([ 1, 0, 0, 1 ]);
	const A = new Float64Array([ 1, 0, 0, 1 ]);
	dsyr.strided( 'upper', 2, 0.0, new Float64Array([ 5, 6 ]), 1, 0, A, 1, 2, 0 );
	assert.deepStrictEqual( A, expected );
});

test( 'dsyr: N=1 edge case', function t() {
	// A(0,0) += alpha * x[0] * x[0] = 2 * 3 * 3 = 18
	const A = new Float64Array([ 5 ]);
	dsyr.strided( 'upper', 1, 2.0, new Float64Array([ 3 ]), 1, 0, A, 1, 1, 0 );
	assert.strictEqual( A[ 0 ], 23 );
});

test( 'dsyr: upper triangle with alpha=2', function t() {
	const expected = new Float64Array([ 3, 0, 0, 4, 9, 0, 6, 12, 19 ]);
	const A = new Float64Array([ 1, 0, 0, 0, 1, 0, 0, 0, 1 ]);
	const x = new Float64Array([ 1, 2, 3 ]);

	dsyr.strided( 'upper', 3, 2.0, x, 1, 0, A, 1, 3, 0 );
	assert.deepStrictEqual( A, expected );
});

test( 'dsyr: x with zeros skips column (upper)', function t() {
	// x=[1,0,3], so j=1 is skipped by the x[jx]!==0 guard
	const expected = new Float64Array([ 2, 0, 0, 0, 1, 0, 3, 0, 10 ]);
	const A = new Float64Array([ 1, 0, 0, 0, 1, 0, 0, 0, 1 ]);
	const x = new Float64Array([ 1, 0, 3 ]);

	dsyr.strided( 'upper', 3, 1.0, x, 1, 0, A, 1, 3, 0 );
	assert.deepStrictEqual( A, expected );
});

test( 'dsyr: x with zeros skips column (lower)', function t() {
	const expected = new Float64Array([ 2, 0, 3, 0, 1, 0, 0, 0, 10 ]);
	const A = new Float64Array([ 1, 0, 0, 0, 1, 0, 0, 0, 1 ]);
	const x = new Float64Array([ 1, 0, 3 ]);

	dsyr.strided( 'lower', 3, 1.0, x, 1, 0, A, 1, 3, 0 );
	assert.deepStrictEqual( A, expected );
});

test( 'dsyr: non-unit stride (strideX=2)', function t() {
	// x data: [1, _, 2, _, 3], strideX=2, offsetX=0 → x=[1,2,3]
	const expected = new Float64Array([ 2, 0, 0, 2, 5, 0, 3, 6, 10 ]);
	const A = new Float64Array([ 1, 0, 0, 0, 1, 0, 0, 0, 1 ]);
	const x = new Float64Array([ 1, 99, 2, 99, 3 ]);

	dsyr.strided( 'upper', 3, 1.0, x, 2, 0, A, 1, 3, 0 );
	assert.deepStrictEqual( A, expected );
});

test( 'dsyr: negative stride (strideX=-1)', function t() {
	// x=[3,2,1] with strideX=-1, offsetX=2 → reads x[2],x[1],x[0] = 1,2,3
	const expected = new Float64Array([ 2, 0, 0, 2, 5, 0, 3, 6, 10 ]);
	const A = new Float64Array([ 1, 0, 0, 0, 1, 0, 0, 0, 1 ]);
	const x = new Float64Array([ 3, 2, 1 ]);

	dsyr.strided( 'upper', 3, 1.0, x, -1, 2, A, 1, 3, 0 );
	assert.deepStrictEqual( A, expected );
});

test( 'dsyr: offsetX non-zero', function t() {
	// x data: [_, 1, 2, 3], offsetX=1 → x=[1,2,3]
	const expected = new Float64Array([ 2, 0, 0, 2, 5, 0, 3, 6, 10 ]);
	const A = new Float64Array([ 1, 0, 0, 0, 1, 0, 0, 0, 1 ]);
	const x = new Float64Array([ 99, 1, 2, 3 ]);

	dsyr.strided( 'upper', 3, 1.0, x, 1, 1, A, 1, 3, 0 );
	assert.deepStrictEqual( A, expected );
});

test( 'dsyr: offsetA non-zero', function t() {
	// A data: [_, 1, 0, 0, 0, 1, 0, 0, 0, 1], offsetA=1
	const expected = new Float64Array([ 99, 2, 0, 0, 2, 5, 0, 3, 6, 10 ]);
	const A = new Float64Array([ 99, 1, 0, 0, 0, 1, 0, 0, 0, 1 ]);
	const x = new Float64Array([ 1, 2, 3 ]);

	dsyr.strided( 'upper', 3, 1.0, x, 1, 0, A, 1, 3, 1 );
	assert.deepStrictEqual( A, expected );
});

test( 'dsyr: row-major layout (strideA1=3, strideA2=1)', function t() {
	// Row-major 3x3 identity: [1,0,0, 0,1,0, 0,0,1]
	// Upper triangle with row-major: elements (i,j) where i<=j
	// x=[1,2,3], alpha=1
	// (0,0)+=1, (0,1)+=2, (0,2)+=3, (1,1)+=4, (1,2)+=6, (2,2)+=9
	// Row-major indices: (0,0)=0, (0,1)=1, (0,2)=2, (1,1)=4, (1,2)=5, (2,2)=8
	const expected = new Float64Array([ 2, 2, 3, 0, 5, 6, 0, 0, 10 ]);
	const A = new Float64Array([ 1, 0, 0, 0, 1, 0, 0, 0, 1 ]);
	const x = new Float64Array([ 1, 2, 3 ]);

	dsyr.strided( 'upper', 3, 1.0, x, 1, 0, A, 3, 1, 0 );
	assert.deepStrictEqual( A, expected );
});

test( 'dsyr: lower triangle, row-major', function t() {
	const expected = new Float64Array([ 2, 0, 0, 2, 5, 0, 3, 6, 10 ]);
	const A = new Float64Array([ 1, 0, 0, 0, 1, 0, 0, 0, 1 ]);
	const x = new Float64Array([ 1, 2, 3 ]);

	dsyr.strided( 'lower', 3, 1.0, x, 1, 0, A, 3, 1, 0 );
	assert.deepStrictEqual( A, expected );
});

// strided validation tests

test( 'dsyr: strided throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		strided( 'invalid', 3, 1.0, new Float64Array( 3 ), 1, 0, new Float64Array( 9 ), 1, 3, 0 ); // eslint-disable-line max-len
	}, TypeError );
});

test( 'dsyr: strided throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		strided( 'upper', -1, 1.0, new Float64Array( 3 ), 1, 0, new Float64Array( 9 ), 1, 3, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'dsyr: strided throws RangeError for zero strideX', function t() {
	assert.throws( function throws() {
		strided( 'upper', 3, 1.0, new Float64Array( 3 ), 0, 0, new Float64Array( 9 ), 1, 3, 0 ); // eslint-disable-line max-len
	}, RangeError );
});

// The blocked kernel normalizes storage via the symmetry identity and blocks
// four columns per pass, so both traversals are reached by varying uplo and
// layout. N=9 exercises the four-wide main loop, the diagonal corner, and the
// scalar remainder. The check also asserts the untouched triangle is intact.

/**
* Computes a reference symmetric rank-1 update with plain loops.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {number} alpha - scalar
* @param {Float64Array} x - vector
* @param {Float64Array} A - matrix to update (copied, not mutated)
* @param {integer} sa1 - stride of the first dimension of A
* @param {integer} sa2 - stride of the second dimension of A
* @returns {Float64Array} updated copy of A
*/
function naiveSyr( uplo, N, alpha, x, A, sa1, sa2 ) { // eslint-disable-line max-params
	const out = new Float64Array( A );
	let store, i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			store = ( uplo === 'upper' ) ? ( i <= j ) : ( i >= j );
			if ( store ) {
				out[ ( i * sa1 ) + ( j * sa2 ) ] += x[ i ] * ( alpha * x[ j ] );
			}
		}
	}
	return out;
}

test( 'dsyr: blocked paths, both uplo x layout, corner + remainder', function t() {
	let expected, layout, uplo, msg, sa1, sa2, A, x, i, u, w;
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
			for ( i = 0; i < N; i++ ) {
				x[ i ] = Math.cos( i + 0.5 );
			}
			x[ 2 ] = 0.0; // exercises the reference `x[j] !== 0` column guard

			expected = naiveSyr( uplo, N, 0.7, x, A, sa1, sa2 );
			strided( uplo, N, 0.7, x, 1, 0, A, sa1, sa2, 0 );
			msg = uplo + '/' + layout;

			// Elementwise over the FULL storage, so the untouched triangle is
			// also verified to be unmodified:
			for ( i = 0; i < N * N; i++ ) {
				assert.ok( Math.abs( A[ i ] - expected[ i ] ) <= 1.0e-13 * ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) ), msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + A[ i ] ); // eslint-disable-line max-len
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
* Returns the inputs of a zero-skip case (as in `test/fortran/test_dsyr.f90`, `zs_dsyr`).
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
		x[ 2 ] = NaN;
	} else {
		A.fill( -0.0 );
		x[ 4 ] = -0.0;
		y[ 1 ] = -0.0;
	}
	return { 'A': A, 'x': x, 'y': y };
}

test( 'dsyr: a zero x(j) skips column j as in the reference (upper): inf (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'inf' );
	A = v.A;
	strided( 'upper', 6, 2.0, v.x, 1, 0, A, 1, 6, 0 );
	assertReference( A, zeroSkipUpperInf.A, 'column-major' );
	v = zeroSkipInputs( 'inf' );
	A = zeroSkipTranspose( v.A, 1 );
	strided( 'upper', 6, 2.0, v.x, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( A, 1 ), zeroSkipUpperInf.A, 'row-major' );
});

test( 'dsyr: a zero x(j) skips column j as in the reference (upper): nan (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'nan' );
	A = v.A;
	strided( 'upper', 6, 2.0, v.x, 1, 0, A, 1, 6, 0 );
	assertReference( A, zeroSkipUpperNan.A, 'column-major' );
	v = zeroSkipInputs( 'nan' );
	A = zeroSkipTranspose( v.A, 1 );
	strided( 'upper', 6, 2.0, v.x, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( A, 1 ), zeroSkipUpperNan.A, 'row-major' );
});

test( 'dsyr: a zero x(j) skips column j as in the reference (upper): signed_zero (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'signed_zero' );
	A = v.A;
	strided( 'upper', 6, 2.0, v.x, 1, 0, A, 1, 6, 0 );
	assertReference( A, zeroSkipUpperSignedZero.A, 'column-major' );
	v = zeroSkipInputs( 'signed_zero' );
	A = zeroSkipTranspose( v.A, 1 );
	strided( 'upper', 6, 2.0, v.x, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( A, 1 ), zeroSkipUpperSignedZero.A, 'row-major' );
});

test( 'dsyr: a zero x(j) skips column j as in the reference (lower): inf (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'inf' );
	A = v.A;
	strided( 'lower', 6, 2.0, v.x, 1, 0, A, 1, 6, 0 );
	assertReference( A, zeroSkipLowerInf.A, 'column-major' );
	v = zeroSkipInputs( 'inf' );
	A = zeroSkipTranspose( v.A, 1 );
	strided( 'lower', 6, 2.0, v.x, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( A, 1 ), zeroSkipLowerInf.A, 'row-major' );
});

test( 'dsyr: a zero x(j) skips column j as in the reference (lower): nan (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'nan' );
	A = v.A;
	strided( 'lower', 6, 2.0, v.x, 1, 0, A, 1, 6, 0 );
	assertReference( A, zeroSkipLowerNan.A, 'column-major' );
	v = zeroSkipInputs( 'nan' );
	A = zeroSkipTranspose( v.A, 1 );
	strided( 'lower', 6, 2.0, v.x, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( A, 1 ), zeroSkipLowerNan.A, 'row-major' );
});

test( 'dsyr: a zero x(j) skips column j as in the reference (lower): signed_zero (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'signed_zero' );
	A = v.A;
	strided( 'lower', 6, 2.0, v.x, 1, 0, A, 1, 6, 0 );
	assertReference( A, zeroSkipLowerSignedZero.A, 'column-major' );
	v = zeroSkipInputs( 'signed_zero' );
	A = zeroSkipTranspose( v.A, 1 );
	strided( 'lower', 6, 2.0, v.x, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( A, 1 ), zeroSkipLowerSignedZero.A, 'row-major' );
});

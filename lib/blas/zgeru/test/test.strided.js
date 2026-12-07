/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgeru from './../lib/strided.js';
import { assertReference } from '../../../../test/harness/exact.js';

// FIXTURES //

import basic_2x3 from './fixtures/basic_2x3.json' with { type: 'json' };
import alpha_2_neg1 from './fixtures/alpha_2_neg1.json' with { type: 'json' };
import alpha_zero from './fixtures/alpha_zero.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import m_zero from './fixtures/m_zero.json' with { type: 'json' };
import stride_2 from './fixtures/stride_2.json' with { type: 'json' };
import neg_incy from './fixtures/neg_incy.json' with { type: 'json' };
import one_by_one from './fixtures/one_by_one.json' with { type: 'json' };
import zeroSkipInf from './fixtures/zero_skip_inf.json' with { type: 'json' };
import zeroSkipNan from './fixtures/zero_skip_nan.json' with { type: 'json' };
import zeroSkipSignedZero from './fixtures/zero_skip_signed_zero.json' with { type: 'json' };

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

/**
* Converts a typed array to a plain array.
*
* @private
* @param {TypedArray} arr - input array
* @returns {Array} output array
*/
function toArray( arr ) {
	const out = [];
	let i;
	for ( i = 0; i < arr.length; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}

// TESTS //

test( 'zgeru: main export is a function', function t() {
	assert.strictEqual( typeof zgeru, 'function' );
});

test( 'zgeru: basic 2x3 rank-1 update', function t() {
	const tc = basic_2x3;

	// A = 2x3 col-major, x = 2-elem, y = 3-elem, alpha = (1,0)
	const A = new Complex128Array([
		1,
		2,
		7,
		8,    // col 1: A(1,1)=1+2i, A(2,1)=7+8i
		3,
		4,
		9,
		10,   // col 2: A(1,2)=3+4i, A(2,2)=9+10i
		5,
		6,
		11,
		12   // col 3: A(1,3)=5+6i, A(2,3)=11+12i
	]);
	const x = new Complex128Array( [ 1, 1, 2, 2 ] );
	const y = new Complex128Array( [ 1, 0, 0, 1, 1, 1 ] );

	zgeru( 2, 3, new Complex128( 1, 0 ), x, 1, 0, y, 1, 0, A, 1, 2, 0 );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zgeru: alpha = (2, -1)', function t() {
	const tc = alpha_2_neg1;

	// A = 2x2 identity, x = [(1,2), (3,4)], y = [(2,1), (1,-1)]
	const A = new Complex128Array([
		1,
		0,
		0,
		0,   // col 1
		0,
		0,
		1,
		0    // col 2
	]);
	const x = new Complex128Array( [ 1, 2, 3, 4 ] );
	const y = new Complex128Array( [ 2, 1, 1, -1 ] );

	zgeru( 2, 2, new Complex128( 2, -1 ), x, 1, 0, y, 1, 0, A, 1, 2, 0 );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zgeru: alpha = 0 (no update)', function t() {
	const tc = alpha_zero;
	const A = new Complex128Array([
		5,
		6,
		7,
		8,

		// Note: the fixture has 8 doubles for a 2x2 matrix, but the alpha_zero test

		// In Fortran only prints the first column since M=2 N=2. Let me check.
		7,
		-1,
		16,
		-5
	]);
	const x = new Complex128Array( [ 1, 1, 2, 2 ] );
	const y = new Complex128Array( [ 3, 3, 4, 4 ] );

	zgeru( 2, 2, new Complex128( 0, 0 ), x, 1, 0, y, 1, 0, A, 1, 2, 0 );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zgeru: N=0 quick return', function t() {
	const tc = n_zero;
	const A = new Complex128Array( [ 5, 6 ] );
	const x = new Complex128Array( [ 1, 1, 2, 2 ] );
	const y = new Complex128Array( [ 3, 3 ] );

	zgeru( 2, 0, new Complex128( 1, 0 ), x, 1, 0, y, 1, 0, A, 1, 2, 0 );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zgeru: M=0 quick return', function t() {
	const tc = m_zero;
	const A = new Complex128Array( [ 5, 6 ] );
	const x = new Complex128Array( [ 1, 1 ] );
	const y = new Complex128Array( [ 3, 3, 4, 4 ] );

	zgeru( 0, 2, new Complex128( 1, 0 ), x, 1, 0, y, 1, 0, A, 1, 2, 0 );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zgeru: non-unit strides (incx=2, incy=2)', function t() {
	const tc = stride_2;

	// x stored: [(1,0), (99,99), (0,1)], stride 2 picks elements 0 and 2

	// y stored: [(2,0), (88,88), (0,2)], stride 2 picks elements 0 and 2
	const A = new Complex128Array([
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0
	]);
	const x = new Complex128Array( [ 1, 0, 99, 99, 0, 1 ] );
	const y = new Complex128Array( [ 2, 0, 88, 88, 0, 2 ] );

	zgeru( 2, 2, new Complex128( 1, 0 ), x, 2, 0, y, 2, 0, A, 1, 2, 0 );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zgeru: negative stride incy=-1', function t() {
	const tc = neg_incy;

	// x = [(1,1), (2,0)], y = [(3,0), (0,3)], incy=-1 reads y in reverse
	const A = new Complex128Array([
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0
	]);
	const x = new Complex128Array( [ 1, 1, 2, 0 ] );
	const y = new Complex128Array( [ 3, 0, 0, 3 ] );

	// In Fortran incy=-1, so y is read backward.

	// In our base.js convention, we pass offset = N-1 = 1, stride = -1
	zgeru( 2, 2, new Complex128( 1, 0 ), x, 1, 0, y, -1, 1, A, 1, 2, 0 );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zgeru: 1x1 matrix', function t() {
	const tc = one_by_one;
	const A = new Complex128Array( [ 1, 1 ] );
	const x = new Complex128Array( [ 2, 3 ] );
	const y = new Complex128Array( [ 4, 5 ] );

	zgeru( 1, 1, new Complex128( 1, 0 ), x, 1, 0, y, 1, 0, A, 1, 1, 0 );
	assertArrayClose( toArray( reinterpret( A, 0 ) ), tc.A, 1e-14, 'A' );
});

test( 'zgeru: y element zero skips column update', function t() {

	const A = new Complex128Array([
		1,
		2,
		3,
		4,   // col 1
		5,
		6,
		7,
		8    // col 2
	]);
	const x = new Complex128Array( [ 10, 20, 30, 40 ] );
	const y = new Complex128Array( [ 0, 0, 1, 0 ] );
	zgeru( 2, 2, new Complex128( 1, 0 ), x, 1, 0, y, 1, 0, A, 1, 2, 0 );
	const Av = toArray( reinterpret( A, 0 ) );
	assertClose( Av[ 0 ], 1, 1e-14, 'A[0,0] re' );
	assertClose( Av[ 1 ], 2, 1e-14, 'A[0,0] im' );
	assertClose( Av[ 2 ], 3, 1e-14, 'A[1,0] re' );
	assertClose( Av[ 3 ], 4, 1e-14, 'A[1,0] im' );
	assertClose( Av[ 4 ], 15, 1e-14, 'A[0,1] re' );
	assertClose( Av[ 5 ], 26, 1e-14, 'A[0,1] im' );
	assertClose( Av[ 6 ], 37, 1e-14, 'A[1,1] re' );
	assertClose( Av[ 7 ], 48, 1e-14, 'A[1,1] im' );
});

test( 'zgeru: offset support', function t() {

	const A = new Complex128Array([
		99,
		99,        // garbage at index 0
		0,
		0,
		0,
		0,   // actual 1x2 col-major matrix starts at index 1
		0,
		0
	]);
	const x = new Complex128Array( [ 88, 88, 2, 3 ] );
	const y = new Complex128Array( [ 77, 77, 4, 5, 6, 7 ] );
	zgeru( 1, 2, new Complex128( 1, 0 ), x, 1, 1, y, 1, 1, A, 1, 1, 1 );
	const Av = toArray( reinterpret( A, 0 ) );
	assertClose( Av[ 0 ], 99, 1e-14, 'garbage re' );
	assertClose( Av[ 1 ], 99, 1e-14, 'garbage im' );
	assertClose( Av[ 2 ], -7, 1e-14, 'A[0,0] re' );
	assertClose( Av[ 3 ], 22, 1e-14, 'A[0,0] im' );
	assertClose( Av[ 4 ], -9, 1e-14, 'A[0,1] re' );
	assertClose( Av[ 5 ], 32, 1e-14, 'A[0,1] im' );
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
* Returns the inputs of a zero-skip case (as in `test/fortran/test_zgeru.f90`, `zs_zgeru`).
*
* @private
* @param {string} kind - `inf`, `nan` or `signed_zero`
* @returns {Object} `A` (interleaved doubles), `x`, `y`
*/
function zeroSkipInputs( kind ) {
	const Av = new Float64Array( 72 );
	const x = new Float64Array( [ 1, 1, -2, 0.5, 3, -1, 4, 2, -5, 1, 6, -2 ] );
	const y = new Float64Array( [ 1, -1, 0, 0, 3, 2, 0, 1, 0, 0, 6, 0.5 ] );
	let k;
	for ( k = 0; k < 36; k++ ) {
		Av[ 2 * k ] = 0.5 * ( k + 1 );
		Av[ ( 2 * k ) + 1 ] = 0.25 * ( k + 1 );
	}
	if ( kind === 'inf' ) {
		x[ 4 ] = Infinity;
	} else if ( kind === 'nan' ) {
		x[ 4 ] = NaN;
	} else {
		Av.fill( -0.0 );
		y[ 8 ] = -0.0;
		y[ 9 ] = -0.0;
	}
	return { 'A': Av, 'x': new Complex128Array( x ), 'y': new Complex128Array( y ) };
}

test( 'zgeru: a zero y(j) skips column j as in the reference: inf (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'inf' );
	A = new Complex128Array( v.A );
	zgeru( 6, 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 1, 6, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipInf.A, 'column-major' );
	v = zeroSkipInputs( 'inf' );
	A = new Complex128Array( zeroSkipTranspose( v.A, 2 ) );
	zgeru( 6, 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( reinterpret( A, 0 ), 2 ), zeroSkipInf.A, 'row-major' );
});

test( 'zgeru: a zero y(j) skips column j as in the reference: nan (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'nan' );
	A = new Complex128Array( v.A );
	zgeru( 6, 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 1, 6, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipNan.A, 'column-major' );
	v = zeroSkipInputs( 'nan' );
	A = new Complex128Array( zeroSkipTranspose( v.A, 2 ) );
	zgeru( 6, 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( reinterpret( A, 0 ), 2 ), zeroSkipNan.A, 'row-major' );
});

test( 'zgeru: a zero y(j) skips column j as in the reference: signed_zero (ticket 0156)', function t() {
	let A;
	let v;
	v = zeroSkipInputs( 'signed_zero' );
	A = new Complex128Array( v.A );
	zgeru( 6, 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 1, 6, 0 );
	assertReference( reinterpret( A, 0 ), zeroSkipSignedZero.A, 'column-major' );
	v = zeroSkipInputs( 'signed_zero' );
	A = new Complex128Array( zeroSkipTranspose( v.A, 2 ) );
	zgeru( 6, 6, new Complex128( 2.0, 1.0 ), v.x, 1, 0, v.y, 1, 0, A, 6, 1, 0 );
	assertReference( zeroSkipTranspose( reinterpret( A, 0 ), 2 ), zeroSkipSignedZero.A, 'row-major' );
});

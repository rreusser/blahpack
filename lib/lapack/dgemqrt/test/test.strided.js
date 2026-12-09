/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-len, max-lines */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import dgemqrt from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const rawLines = readFileSync( path.join( fixtureDir, 'dgemqrt.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = rawLines.map( parseLine );


// FUNCTIONS //

/**
* Parse a JSON line into a fixture case.
*
* @private
* @param {string} line - a JSON-encoded fixture case
* @returns {Object} parsed fixture case
*/
function parseLine( line ) {
	return JSON.parse( line );
}

/**
* Locate a fixture case by name.
*
* @private
* @param {string} name - case name
* @returns {Object} fixture case
*/
function findCase( name ) {
	return fixture.find( matchByName );

	/**
	* Whether a case has the desired name.
	*
	* @private
	* @param {Object} t - candidate case
	* @returns {boolean} true if names match
	*/
	function matchByName( t ) {
		return t.name === name;
	}
}

/**
* Asserts that two arrays agree normwise: each error divided by the array's largest |expected|.
*
* @private
* @param {Array} actual - actual values
* @param {Array} expected - expected values
* @param {number} tol - relative tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	// Normwise: a round trip reproduces its input only to rounding, and entries
	// near zero can only be judged against the array's scale (ticket 0145).
	scale = 0.0;
	for ( i = 0; i < expected.length; i++ ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) / scale <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}

/**
* Convert a typed array to a plain array.
*
* @private
* @param {TypedArray} arr - typed array
* @returns {Array} plain array
*/
function toArray( arr ) {
	const out = [];
	let i;
	for ( i = 0; i < arr.length; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}

/**
* Construct V/T from the small fixture (M=4, N=3, K=3, NB=2).
*
* @private
* @returns {Object} { V, T } as Float64Arrays in column-major layout
*/
function smallVT() {
	const tc = findCase( 'qr_factors_small' );
	return {
		'V': new Float64Array( tc.v ),
		'T': new Float64Array( tc.t )
	};
}

/**
* Construct V/T from the multi-block fixture (M=10, N=10, K=8, NB=3).
*
* @private
* @returns {Object} { V, T } as Float64Arrays in column-major layout
*/
function blockVT() {
	const tc = findCase( 'qr_factors_block' );
	return {
		'V': new Float64Array( tc.v ),
		'T': new Float64Array( tc.t )
	};
}

/**
* Construct V/T from the single-block fixture (M=5, N=4, K=4, NB=4).
*
* @private
* @returns {Object} { V, T } as Float64Arrays in column-major layout
*/
function singleVT() {
	const tc = findCase( 'qr_factors_single' );
	return {
		'V': new Float64Array( tc.v ),
		'T': new Float64Array( tc.t )
	};
}

/**
* Build an M-by-N column-major identity (square N=M only when M===N).
*
* @private
* @param {NonNegativeInteger} m - rows
* @param {NonNegativeInteger} n - columns
* @param {NonNegativeInteger} ld - leading dimension
* @returns {Float64Array} identity matrix in column-major form
*/
function eye( m, n, ld ) {
	const k = ( m < n ) ? m : n;
	const C = new Float64Array( ld * n );
	let i;
	for ( i = 0; i < k; i++ ) {
		C[ ( i * ld ) + i ] = 1.0;
	}
	return C;
}

// The Fortran test fills its inputs with gfortran's COS and SIN (the platform libm), which differ from V8's Math.cos
// and Math.sin by one ulp at these integer arguments; the inputs must match bit for bit for the outputs to.
const LIBM_COS = {
	'6': 0.960170286650366,
	'20': 0.408082061813392
};
const LIBM_SIN = {
	'4': -0.7568024953079283
};

/**
* Returns cos(k) as the Fortran test's libm computes it.
*
* @private
* @param {integer} k - argument
* @returns {number} cosine
*/
function libmCos( k ) {
	return ( LIBM_COS[ k ] === void 0 ) ? Math.cos( k ) : LIBM_COS[ k ];
}

/**
* Returns sin(k) as the Fortran test's libm computes it.
*
* @private
* @param {integer} k - argument
* @returns {number} sine
*/
function libmSin( k ) {
	return ( LIBM_SIN[ k ] === void 0 ) ? Math.sin( k ) : LIBM_SIN[ k ];
}

/**
* Fill a column-major M-by-N buffer using `cos((i+1)+(j+1))+0.5`.
*
* @private
* @param {Float64Array} buf - destination buffer (length >= ld*N)
* @param {NonNegativeInteger} m - rows
* @param {NonNegativeInteger} n - columns
* @param {NonNegativeInteger} ld - leading dimension
*/
function fillCos( buf, m, n, ld ) {
	let i, j;
	for ( j = 0; j < n; j++ ) {
		for ( i = 0; i < m; i++ ) {
			buf[ ( j * ld ) + i ] = libmCos( ( i + 1 ) + ( j + 1 ) ) + 0.5;
		}
	}
}

/**
* Fill a column-major M-by-N buffer using `sin((i+1)+2*(j+1))`.
*
* @private
* @param {Float64Array} buf - destination buffer (length >= ld*N)
* @param {NonNegativeInteger} m - rows
* @param {NonNegativeInteger} n - columns
* @param {NonNegativeInteger} ld - leading dimension
*/
function fillSin( buf, m, n, ld ) {
	let i, j;
	for ( j = 0; j < n; j++ ) {
		for ( i = 0; i < m; i++ ) {
			buf[ ( j * ld ) + i ] = libmSin( ( i + 1 ) + ( 2 * ( j + 1 ) ) );
		}
	}
}

/**
* Allocate a column-major 3x4 dense test matrix.
*
* @private
* @returns {Float64Array} 3x4 column-major matrix
*/
function rect34() {
	const C = new Float64Array( 12 );
	C[ 0 ] = 1.0;
	C[ 1 ] = 0.0;
	C[ 2 ] = 2.0;
	C[ 3 ] = 2.0;
	C[ 4 ] = 1.0;
	C[ 5 ] = -1.0;
	C[ 6 ] = -1.0;
	C[ 7 ] = 3.0;
	C[ 8 ] = 0.0;
	C[ 9 ] = 4.0;
	C[ 10 ] = -2.0;
	C[ 11 ] = 1.0;
	return C;
}

/**
* Allocate a column-major 4x4 dense test matrix.
*
* @private
* @returns {Float64Array} 4x4 column-major matrix
*/
function dense44() {
	const C = new Float64Array( 16 );
	C[ 0 ] = 1.0;
	C[ 1 ] = 2.0;
	C[ 2 ] = -1.0;
	C[ 3 ] = 3.0;
	C[ 4 ] = -2.0;
	C[ 5 ] = 1.0;
	C[ 6 ] = 4.0;
	C[ 7 ] = 0.0;
	C[ 8 ] = 3.0;
	C[ 9 ] = -1.0;
	C[ 10 ] = 2.0;
	C[ 11 ] = 1.0;
	C[ 12 ] = 0.0;
	C[ 13 ] = 5.0;
	C[ 14 ] = -2.0;
	C[ 15 ] = 4.0;
	return C;
}


// TESTS //

test( 'dgemqrt: left, no-transpose -> Q*I (small, NB=2, K=3)', function t() {

	const tc = findCase( 'left_notrans' );
	const vt = smallVT();
	const C = eye( 4, 4, 4 );
	const WORK = new Float64Array( 4 * 2 );
	const info = dgemqrt( 'left', 'no-transpose', 4, 4, 3, 2, vt.V, 1, 4, 0, vt.T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( toArray( C ), tc.c, 'c' );
});

test( 'dgemqrt: left, transpose -> Q^T*I (small)', function t() {

	const tc = findCase( 'left_trans' );
	const vt = smallVT();
	const C = eye( 4, 4, 4 );
	const WORK = new Float64Array( 4 * 2 );
	const info = dgemqrt( 'left', 'transpose', 4, 4, 3, 2, vt.V, 1, 4, 0, vt.T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( toArray( C ), tc.c, 'c' );
});

test( 'dgemqrt: right, no-transpose, rectangular C(3,4) (small)', function t() {

	const tc = findCase( 'right_notrans_rect' );
	const vt = smallVT();
	const C = rect34();
	const WORK = new Float64Array( 3 * 2 );
	const info = dgemqrt( 'right', 'no-transpose', 3, 4, 3, 2, vt.V, 1, 4, 0, vt.T, 1, 2, 0, C, 1, 3, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( toArray( C ), tc.c, 'c' );
});

test( 'dgemqrt: right, transpose, rectangular C(3,4) (small)', function t() {

	const tc = findCase( 'right_trans_rect' );
	const vt = smallVT();
	const C = rect34();
	const WORK = new Float64Array( 3 * 2 );
	const info = dgemqrt( 'right', 'transpose', 3, 4, 3, 2, vt.V, 1, 4, 0, vt.T, 1, 2, 0, C, 1, 3, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( toArray( C ), tc.c, 'c' );
});

test( 'dgemqrt: left, no-transpose on dense 4x4 (small)', function t() {

	const tc = findCase( 'left_notrans_dense' );
	const vt = smallVT();
	const C = dense44();
	const WORK = new Float64Array( 4 * 2 );
	const info = dgemqrt( 'left', 'no-transpose', 4, 4, 3, 2, vt.V, 1, 4, 0, vt.T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( toArray( C ), tc.c, 'c' );
});

test( 'dgemqrt: left, transpose on dense 4x4 (small)', function t() {

	const tc = findCase( 'left_trans_dense' );
	const vt = smallVT();
	const C = dense44();
	const WORK = new Float64Array( 4 * 2 );
	const info = dgemqrt( 'left', 'transpose', 4, 4, 3, 2, vt.V, 1, 4, 0, vt.T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( toArray( C ), tc.c, 'c' );
});

test( 'dgemqrt: M=0 quick return', function t() {

	const tc = findCase( 'm_zero' );
	const vt = smallVT();
	const C = new Float64Array( 1 );
	const WORK = new Float64Array( 1 );
	const info = dgemqrt( 'left', 'no-transpose', 0, 4, 0, 2, vt.V, 1, 4, 0, vt.T, 1, 2, 0, C, 1, 1, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
});

test( 'dgemqrt: N=0 quick return', function t() {

	const tc = findCase( 'n_zero' );
	const vt = smallVT();
	const C = new Float64Array( 1 );
	const WORK = new Float64Array( 1 );
	const info = dgemqrt( 'left', 'no-transpose', 4, 0, 0, 2, vt.V, 1, 4, 0, vt.T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
});

test( 'dgemqrt: K=0 quick return (C unchanged)', function t() {

	const tc = findCase( 'k_zero' );
	const vt = smallVT();
	const C = eye( 4, 4, 4 );
	const Cexp = eye( 4, 4, 4 );
	const WORK = new Float64Array( 4 * 2 );
	const info = dgemqrt( 'left', 'no-transpose', 4, 4, 0, 2, vt.V, 1, 4, 0, vt.T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( toArray( C ), toArray( Cexp ), 'c unchanged' );
});

test( 'dgemqrt: left, no-transpose (multi-block, M=10, K=8, NB=3)', function t() {

	const tc = findCase( 'left_notrans_block' );
	const vt = blockVT();
	const C = new Float64Array( 100 );
	fillCos( C, 10, 10, 10 );
	const WORK = new Float64Array( 10 * 3 );
	const info = dgemqrt( 'left', 'no-transpose', 10, 10, 8, 3, vt.V, 1, 10, 0, vt.T, 1, 3, 0, C, 1, 10, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( toArray( C ), tc.c, 'c' );
});

test( 'dgemqrt: left, transpose (multi-block)', function t() {

	const tc = findCase( 'left_trans_block' );
	const vt = blockVT();
	const C = new Float64Array( 100 );
	fillCos( C, 10, 10, 10 );
	const WORK = new Float64Array( 10 * 3 );
	const info = dgemqrt( 'left', 'transpose', 10, 10, 8, 3, vt.V, 1, 10, 0, vt.T, 1, 3, 0, C, 1, 10, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( toArray( C ), tc.c, 'c' );
});

test( 'dgemqrt: right, no-transpose (multi-block)', function t() {

	const tc = findCase( 'right_notrans_block' );
	const vt = blockVT();
	const C = new Float64Array( 100 );
	fillCos( C, 10, 10, 10 );
	const WORK = new Float64Array( 10 * 3 );
	const info = dgemqrt( 'right', 'no-transpose', 10, 10, 8, 3, vt.V, 1, 10, 0, vt.T, 1, 3, 0, C, 1, 10, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( toArray( C ), tc.c, 'c' );
});

test( 'dgemqrt: right, transpose (multi-block)', function t() {

	const tc = findCase( 'right_trans_block' );
	const vt = blockVT();
	const C = new Float64Array( 100 );
	fillCos( C, 10, 10, 10 );
	const WORK = new Float64Array( 10 * 3 );
	const info = dgemqrt( 'right', 'transpose', 10, 10, 8, 3, vt.V, 1, 10, 0, vt.T, 1, 3, 0, C, 1, 10, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( toArray( C ), tc.c, 'c' );
});

test( 'dgemqrt: left, no-transpose (single-block, NB == K)', function t() {

	const tc = findCase( 'left_notrans_single' );
	const vt = singleVT();
	const C = new Float64Array( 25 );
	fillSin( C, 5, 5, 5 );
	const WORK = new Float64Array( 5 * 4 );
	const info = dgemqrt( 'left', 'no-transpose', 5, 5, 4, 4, vt.V, 1, 5, 0, vt.T, 1, 4, 0, C, 1, 5, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( toArray( C ), tc.c, 'c' );
});

test( 'dgemqrt: left, transpose (single-block)', function t() {

	const tc = findCase( 'left_trans_single' );
	const vt = singleVT();
	const C = new Float64Array( 25 );
	fillSin( C, 5, 5, 5 );
	const WORK = new Float64Array( 5 * 4 );
	const info = dgemqrt( 'left', 'transpose', 5, 5, 4, 4, vt.V, 1, 5, 0, vt.T, 1, 4, 0, C, 1, 5, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( toArray( C ), tc.c, 'c' );
});

test( 'dgemqrt: round trip Q^T * Q * C === C (left, multi-block)', function t() {

	const vt = blockVT();
	const C = new Float64Array( 100 );
	const Corig = new Float64Array( 100 );
	fillCos( C, 10, 10, 10 );
	Corig.set( C );
	const WORK = new Float64Array( 10 * 3 );
	dgemqrt( 'left', 'no-transpose', 10, 10, 8, 3, vt.V, 1, 10, 0, vt.T, 1, 3, 0, C, 1, 10, 0, WORK, 1, 0 );
	dgemqrt( 'left', 'transpose', 10, 10, 8, 3, vt.V, 1, 10, 0, vt.T, 1, 3, 0, C, 1, 10, 0, WORK, 1, 0 );
	assertArrayClose( toArray( C ), toArray( Corig ), 1e-12, 'C round trip' );
});

test( 'dgemqrt: round trip C * Q * Q^T === C (right, multi-block)', function t() {

	const vt = blockVT();
	const C = new Float64Array( 100 );
	const Corig = new Float64Array( 100 );
	fillCos( C, 10, 10, 10 );
	Corig.set( C );
	const WORK = new Float64Array( 10 * 3 );
	dgemqrt( 'right', 'no-transpose', 10, 10, 8, 3, vt.V, 1, 10, 0, vt.T, 1, 3, 0, C, 1, 10, 0, WORK, 1, 0 );
	dgemqrt( 'right', 'transpose', 10, 10, 8, 3, vt.V, 1, 10, 0, vt.T, 1, 3, 0, C, 1, 10, 0, WORK, 1, 0 );
	assertArrayClose( toArray( C ), toArray( Corig ), 1e-12, 'C round trip' );
});

test( 'dgemqrt: validator rejects invalid side', function t() {
	const WORK = new Float64Array( 8 );
	const V = new Float64Array( 12 );
	const T = new Float64Array( 6 );
	const C = new Float64Array( 16 );
	assert.throws( function bad() {
		dgemqrt( 'L', 'no-transpose', 4, 4, 3, 2, V, 1, 4, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	}, TypeError );
});

test( 'dgemqrt: validator rejects invalid trans', function t() {
	const WORK = new Float64Array( 8 );
	const V = new Float64Array( 12 );
	const T = new Float64Array( 6 );
	const C = new Float64Array( 16 );
	assert.throws( function bad() {
		dgemqrt( 'left', 'T', 4, 4, 3, 2, V, 1, 4, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	}, TypeError );
});

test( 'dgemqrt: rejects conjugate-transpose, which the reference rejects (INFO = -2)', function t() {
	// Regression (tickets/0014): stdlib's isTransposeOperation accepted it, and
	// base.js matched no branch for side='left', returning C unchanged.
	const WORK = new Float64Array( 8 );
	const V = new Float64Array( 12 );
	const T = new Float64Array( 6 );
	const C = new Float64Array( 16 );
	assert.throws( function bad() {
		dgemqrt( 'left', 'conjugate-transpose', 4, 4, 3, 2, V, 1, 4, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	}, TypeError );
});

test( 'dgemqrt: validator rejects negative M, N, K', function t() {
	const WORK = new Float64Array( 8 );
	const V = new Float64Array( 12 );
	const T = new Float64Array( 6 );
	const C = new Float64Array( 16 );
	assert.throws( function bad1() {
		dgemqrt( 'left', 'no-transpose', -1, 4, 3, 2, V, 1, 4, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	}, RangeError );
	assert.throws( function bad2() {
		dgemqrt( 'left', 'no-transpose', 4, -1, 3, 2, V, 1, 4, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	}, RangeError );
	assert.throws( function bad3() {
		dgemqrt( 'left', 'no-transpose', 4, 4, -1, 2, V, 1, 4, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	}, RangeError );
});

test( 'dgemqrt: validator rejects invalid nb', function t() {
	const WORK = new Float64Array( 8 );
	const V = new Float64Array( 12 );
	const T = new Float64Array( 6 );
	const C = new Float64Array( 16 );
	assert.throws( function bad() {
		dgemqrt( 'left', 'no-transpose', 4, 4, 3, 0, V, 1, 4, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	}, RangeError );
	assert.throws( function bad2() {
		dgemqrt( 'left', 'no-transpose', 4, 4, 3, 5, V, 1, 4, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	}, RangeError );
});

test( 'dgemqrt: validator rejects K > Q', function t() {
	const WORK = new Float64Array( 8 );
	const V = new Float64Array( 12 );
	const T = new Float64Array( 6 );
	const C = new Float64Array( 16 );
	assert.throws( function bad1() {
		dgemqrt( 'left', 'no-transpose', 2, 4, 3, 2, V, 1, 4, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	}, RangeError );
	assert.throws( function bad2() {
		dgemqrt( 'right', 'no-transpose', 4, 2, 3, 2, V, 1, 4, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	}, RangeError );
});

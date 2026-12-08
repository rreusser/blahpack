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
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgemlqt from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const rawLines = readFileSync( path.join( fixtureDir, 'zgemlqt.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = rawLines.map( parseLine );


// VARIABLES //

// The Fortran test fills its inputs with gfortran's COS and SIN (the platform libm), which differ from V8's Math.cos
// and Math.sin by one ulp at these integer arguments (1 to 40); the inputs must match bit for bit for the outputs to.
const LIBM_COS = {
	'6': 0.960170286650366,
	'20': 0.408082061813392
};
const LIBM_SIN = {
	'4': -0.7568024953079283,
	'21': 0.836655638536056,
	'24': -0.9055783620066239,
	'26': 0.7625584504796027
};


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
	* @returns {boolean} `true` if names match
	*/
	function matchByName( t ) {
		return t.name === name;
	}
}

/**
* Build a `Complex128Array` from an interleaved `[re,im,re,im,...]` array.
*
* @private
* @param {Array} arr - interleaved real/imaginary values
* @returns {Complex128Array} complex array view over a fresh buffer
*/
function toComplex( arr ) {
	const out = new Float64Array( arr.length );
	let i;
	for ( i = 0; i < arr.length; i++ ) {
		out[ i ] = arr[ i ];
	}
	return new Complex128Array( out.buffer );
}

/**
* Asserts that two numbers are approximately equal.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - relative tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Build V/T as `Complex128Array` from the small fixture (K=3, Q=4 (left), MB=2).
*
* @private
* @returns {Object} `{ V, T }` complex arrays in column-major layout
*/
function smallVT() {
	const tc = findCase( 'lq_factors_small' );
	return {
		'V': toComplex( tc.v ),
		'T': toComplex( tc.t )
	};
}

/**
* Build V/T as `Complex128Array` from the right-side small fixture (K=3, Q=3, MB=2).
*
* @private
* @returns {Object} `{ V, T }` complex arrays in column-major layout
*/
function rsmallVT() {
	const tc = findCase( 'lq_factors_rsmall' );
	return {
		'V': toComplex( tc.v ),
		'T': toComplex( tc.t )
	};
}

/**
* Build V/T as `Complex128Array` from the multi-block fixture (K=8, Q=10, MB=3).
*
* @private
* @returns {Object} `{ V, T }` complex arrays in column-major layout
*/
function blockVT() {
	const tc = findCase( 'lq_factors_block' );
	return {
		'V': toComplex( tc.v ),
		'T': toComplex( tc.t )
	};
}

/**
* Build V/T as `Complex128Array` from the single-block fixture (K=4, Q=5, MB=4).
*
* @private
* @returns {Object} `{ V, T }` complex arrays in column-major layout
*/
function singleVT() {
	const tc = findCase( 'lq_factors_single' );
	return {
		'V': toComplex( tc.v ),
		'T': toComplex( tc.t )
	};
}

/**
* Build a complex M-by-N column-major identity (square N=M only when M===N).
*
* @private
* @param {NonNegativeInteger} m - rows
* @param {NonNegativeInteger} n - columns
* @param {NonNegativeInteger} ld - leading dimension
* @returns {Complex128Array} identity matrix in column-major form
*/
function eye( m, n, ld ) {
	let i;
	const C = new Complex128Array( ld * n );
	const Cv = reinterpret( C, 0 );
	const k = ( m < n ) ? m : n;
	for ( i = 0; i < k; i++ ) {
		Cv[ ( ( ( i * ld ) + i ) * 2 ) ] = 1.0;
	}
	return C;
}

/**
* Build the dense complex 4x4 test matrix used in the Fortran test.
*
* @private
* @returns {Complex128Array} 4x4 column-major matrix
*/
function dense44() {
	const raw = [
		1.0,
		0.5,
		2.0,
		-0.3,
		-1.0,
		0.4,
		3.0,
		-0.2,
		-2.0,
		0.1,
		1.0,
		0.4,
		4.0,
		-0.5,
		0.0,
		0.3,
		3.0,
		-0.4,
		-1.0,
		0.2,
		2.0,
		0.5,
		1.0,
		-0.1,
		0.0,
		0.3,
		5.0,
		-0.2,
		-2.0,
		0.4,
		4.0,
		0.1
	];
	return toComplex( raw );
}

/**
* Build the dense rectangular complex 4x3 test matrix used in the Fortran test.
*
* @private
* @returns {Complex128Array} 4x3 column-major matrix
*/
function rect43() {
	const raw = [
		1.0,
		0.3,
		0.0,
		0.2,
		2.0,
		-0.1,
		-1.0,
		0.4,
		2.0,
		-0.4,
		1.0,
		0.5,
		-1.0,
		0.2,
		3.0,
		-0.3,
		-1.0,
		0.5,
		3.0,
		-0.2,
		0.0,
		0.4,
		-2.0,
		0.1
	];
	return toComplex( raw );
}

/**
* Returns cos(k) as the Fortran test's libm computes it (V8's Math.cos differs by one ulp at some integers).
*
* @private
* @param {integer} k - argument
* @returns {number} cosine
*/
function libmCos( k ) {
	return ( LIBM_COS[ k ] === void 0 ) ? Math.cos( k ) : LIBM_COS[ k ];
}

/**
* Returns sin(k) as the Fortran test's libm computes it (V8's Math.sin differs by one ulp at some integers).
*
* @private
* @param {integer} k - argument
* @returns {number} sine
*/
function libmSin( k ) {
	return ( LIBM_SIN[ k ] === void 0 ) ? Math.sin( k ) : LIBM_SIN[ k ];
}

/**
* Fill a column-major complex M-by-N buffer using the same recipe as the multi-block Fortran test.
*
* @private
* @param {Complex128Array} buf - destination buffer (length >= ld*N)
* @param {NonNegativeInteger} m - rows
* @param {NonNegativeInteger} n - columns
* @param {NonNegativeInteger} ld - leading dimension
*/
function fillCLL( buf, m, n, ld ) {
	let idx;
	const bv = reinterpret( buf, 0 );
	let i, j;
	for ( j = 0; j < n; j++ ) {
		for ( i = 0; i < m; i++ ) {
			idx = ( ( j * ld ) + i ) * 2;
			bv[ idx ] = libmCos( ( i + 1 ) + ( j + 1 ) ) + 0.5;
			bv[ idx + 1 ] = 0.3 * libmSin( ( i + 1 ) + ( 2 * ( j + 1 ) ) );
		}
	}
}

/**
* Fill a column-major complex M-by-N buffer used in the single-block test.
*
* @private
* @param {Complex128Array} buf - destination buffer
* @param {NonNegativeInteger} m - rows
* @param {NonNegativeInteger} n - columns
* @param {NonNegativeInteger} ld - leading dimension
*/
function fillSingleC( buf, m, n, ld ) {
	let idx;
	const bv = reinterpret( buf, 0 );
	let i, j;
	for ( j = 0; j < n; j++ ) {
		for ( i = 0; i < m; i++ ) {
			idx = ( ( j * ld ) + i ) * 2;
			bv[ idx ] = libmSin( ( i + 1 ) + ( 2 * ( j + 1 ) ) );
			bv[ idx + 1 ] = 0.2 * libmCos( ( 2 * ( i + 1 ) ) + ( j + 1 ) );
		}
	}
}


// TESTS //

test( 'zgemlqt: left, no-transpose -> Q*I (small, MB=2, K=3)', function t() {

	const tc = findCase( 'left_notrans' );
	const vt = smallVT();
	const C = eye( 4, 4, 4 );
	const WORK = new Complex128Array( 4 * 2 );

	// V is K(=3)-by-Q(=4) column-major: strideV1=1, strideV2=3 (LDV=K).
	const info = zgemlqt( 'left', 'no-transpose', 4, 4, 3, 2, vt.V, 1, 3, 0, vt.T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zgemlqt: left, conjugate-transpose -> Q^H*I (small)', function t() {

	const tc = findCase( 'left_ctrans' );
	const vt = smallVT();
	const C = eye( 4, 4, 4 );
	const WORK = new Complex128Array( 4 * 2 );
	const info = zgemlqt( 'left', 'conjugate-transpose', 4, 4, 3, 2, vt.V, 1, 3, 0, vt.T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zgemlqt: right, no-transpose, rectangular C(4,3) (small)', function t() {

	const tc = findCase( 'right_notrans_rect' );
	const vt = rsmallVT();
	const C = rect43();
	const WORK = new Complex128Array( 4 * 2 );

	// V here is K(=3)-by-Q(=3) column-major: strideV1=1, strideV2=3.
	const info = zgemlqt( 'right', 'no-transpose', 4, 3, 3, 2, vt.V, 1, 3, 0, vt.T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zgemlqt: right, conjugate-transpose, rectangular C(4,3) (small)', function t() {

	const tc = findCase( 'right_ctrans_rect' );
	const vt = rsmallVT();
	const C = rect43();
	const WORK = new Complex128Array( 4 * 2 );
	const info = zgemlqt( 'right', 'conjugate-transpose', 4, 3, 3, 2, vt.V, 1, 3, 0, vt.T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zgemlqt: left, no-transpose on dense 4x4 (small)', function t() {

	const tc = findCase( 'left_notrans_dense' );
	const vt = smallVT();
	const C = dense44();
	const WORK = new Complex128Array( 4 * 2 );
	const info = zgemlqt( 'left', 'no-transpose', 4, 4, 3, 2, vt.V, 1, 3, 0, vt.T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zgemlqt: left, conjugate-transpose on dense 4x4 (small)', function t() {

	const tc = findCase( 'left_ctrans_dense' );
	const vt = smallVT();
	const C = dense44();
	const WORK = new Complex128Array( 4 * 2 );
	const info = zgemlqt( 'left', 'conjugate-transpose', 4, 4, 3, 2, vt.V, 1, 3, 0, vt.T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zgemlqt: M=0 quick return', function t() {

	const tc = findCase( 'm_zero' );
	const vt = smallVT();
	const C = new Complex128Array( 1 );
	const WORK = new Complex128Array( 1 );
	const info = zgemlqt( 'left', 'no-transpose', 0, 4, 0, 2, vt.V, 1, 3, 0, vt.T, 1, 2, 0, C, 1, 1, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
});

test( 'zgemlqt: N=0 quick return', function t() {

	const tc = findCase( 'n_zero' );
	const vt = smallVT();
	const C = new Complex128Array( 1 );
	const WORK = new Complex128Array( 1 );
	const info = zgemlqt( 'left', 'no-transpose', 4, 0, 0, 2, vt.V, 1, 3, 0, vt.T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
});

test( 'zgemlqt: K=0 quick return (C unchanged)', function t() {

	const tc = findCase( 'k_zero' );
	const vt = smallVT();
	const C = eye( 4, 4, 4 );
	const Cexp = eye( 4, 4, 4 );
	const WORK = new Complex128Array( 4 * 2 );
	const info = zgemlqt( 'left', 'no-transpose', 4, 4, 0, 2, vt.V, 1, 3, 0, vt.T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( reinterpret( C, 0 ), reinterpret( Cexp, 0 ), 'c unchanged' );
});

test( 'zgemlqt: left, no-transpose (multi-block, M=10, K=8, MB=3)', function t() {

	const tc = findCase( 'left_notrans_block' );
	const vt = blockVT();
	const C = new Complex128Array( 100 );
	fillCLL( C, 10, 10, 10 );
	const WORK = new Complex128Array( 10 * 3 );

	// V is K(=8)-by-Q(=10) column-major: strideV1=1, strideV2=8.
	const info = zgemlqt( 'left', 'no-transpose', 10, 10, 8, 3, vt.V, 1, 8, 0, vt.T, 1, 3, 0, C, 1, 10, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zgemlqt: left, conjugate-transpose (multi-block)', function t() {

	const tc = findCase( 'left_ctrans_block' );
	const vt = blockVT();
	const C = new Complex128Array( 100 );
	fillCLL( C, 10, 10, 10 );
	const WORK = new Complex128Array( 10 * 3 );
	const info = zgemlqt( 'left', 'conjugate-transpose', 10, 10, 8, 3, vt.V, 1, 8, 0, vt.T, 1, 3, 0, C, 1, 10, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zgemlqt: right, no-transpose (multi-block)', function t() {

	const tc = findCase( 'right_notrans_block' );
	const vt = blockVT();
	const C = new Complex128Array( 100 );
	fillCLL( C, 10, 10, 10 );
	const WORK = new Complex128Array( 10 * 3 );
	const info = zgemlqt( 'right', 'no-transpose', 10, 10, 8, 3, vt.V, 1, 8, 0, vt.T, 1, 3, 0, C, 1, 10, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zgemlqt: right, conjugate-transpose (multi-block)', function t() {

	const tc = findCase( 'right_ctrans_block' );
	const vt = blockVT();
	const C = new Complex128Array( 100 );
	fillCLL( C, 10, 10, 10 );
	const WORK = new Complex128Array( 10 * 3 );
	const info = zgemlqt( 'right', 'conjugate-transpose', 10, 10, 8, 3, vt.V, 1, 8, 0, vt.T, 1, 3, 0, C, 1, 10, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zgemlqt: left, no-transpose (single-block, MB == K)', function t() {

	const tc = findCase( 'left_notrans_single' );
	const vt = singleVT();
	const C = new Complex128Array( 25 );
	fillSingleC( C, 5, 5, 5 );
	const WORK = new Complex128Array( 5 * 4 );

	// V is K(=4)-by-Q(=5) column-major: strideV1=1, strideV2=4.
	const info = zgemlqt( 'left', 'no-transpose', 5, 5, 4, 4, vt.V, 1, 4, 0, vt.T, 1, 4, 0, C, 1, 5, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zgemlqt: left, conjugate-transpose (single-block)', function t() {

	const tc = findCase( 'left_ctrans_single' );
	const vt = singleVT();
	const C = new Complex128Array( 25 );
	fillSingleC( C, 5, 5, 5 );
	const WORK = new Complex128Array( 5 * 4 );
	const info = zgemlqt( 'left', 'conjugate-transpose', 5, 5, 4, 4, vt.V, 1, 4, 0, vt.T, 1, 4, 0, C, 1, 5, 0, WORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( reinterpret( C, 0 ) ), tc.c, 'c' );
});

test( 'zgemlqt: round trip Q^H * Q * C === C (left, multi-block)', function t() {
	let i;

	const vt = blockVT();
	const C = new Complex128Array( 100 );
	const Corig = new Complex128Array( 100 );
	fillCLL( C, 10, 10, 10 );
	fillCLL( Corig, 10, 10, 10 );
	const WORK = new Complex128Array( 10 * 3 );
	zgemlqt( 'left', 'no-transpose', 10, 10, 8, 3, vt.V, 1, 8, 0, vt.T, 1, 3, 0, C, 1, 10, 0, WORK, 1, 0 );
	zgemlqt( 'left', 'conjugate-transpose', 10, 10, 8, 3, vt.V, 1, 8, 0, vt.T, 1, 3, 0, C, 1, 10, 0, WORK, 1, 0 );
	const Cv = reinterpret( C, 0 );
	const Cv2 = reinterpret( Corig, 0 );
	for ( i = 0; i < Cv.length; i++ ) {
		assertClose( Cv[ i ], Cv2[ i ], 1e-11, 'C round trip[' + i + ']' );
	}
});

test( 'zgemlqt: round trip C * Q * Q^H === C (right, multi-block)', function t() {
	let i;

	const vt = blockVT();
	const C = new Complex128Array( 100 );
	const Corig = new Complex128Array( 100 );
	fillCLL( C, 10, 10, 10 );
	fillCLL( Corig, 10, 10, 10 );
	const WORK = new Complex128Array( 10 * 3 );
	zgemlqt( 'right', 'no-transpose', 10, 10, 8, 3, vt.V, 1, 8, 0, vt.T, 1, 3, 0, C, 1, 10, 0, WORK, 1, 0 );
	zgemlqt( 'right', 'conjugate-transpose', 10, 10, 8, 3, vt.V, 1, 8, 0, vt.T, 1, 3, 0, C, 1, 10, 0, WORK, 1, 0 );
	const Cv = reinterpret( C, 0 );
	const Cv2 = reinterpret( Corig, 0 );
	for ( i = 0; i < Cv.length; i++ ) {
		assertClose( Cv[ i ], Cv2[ i ], 1e-11, 'C round trip[' + i + ']' );
	}
});

test( 'zgemlqt: validator rejects invalid side', function t() {
	const WORK = new Complex128Array( 8 );
	const V = new Complex128Array( 12 );
	const T = new Complex128Array( 6 );
	const C = new Complex128Array( 16 );
	assert.throws( function bad() {
		zgemlqt( 'L', 'no-transpose', 4, 4, 3, 2, V, 1, 3, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	}, TypeError );
});

test( 'zgemlqt: validator rejects invalid trans (transpose not allowed)', function t() {
	const WORK = new Complex128Array( 8 );
	const V = new Complex128Array( 12 );
	const T = new Complex128Array( 6 );
	const C = new Complex128Array( 16 );
	assert.throws( function bad1() {
		zgemlqt( 'left', 'C', 4, 4, 3, 2, V, 1, 3, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	}, TypeError );
	assert.throws( function bad2() {
		zgemlqt( 'left', 'transpose', 4, 4, 3, 2, V, 1, 3, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	}, TypeError );
});

test( 'zgemlqt: validator rejects negative M, N, K', function t() {
	const WORK = new Complex128Array( 8 );
	const V = new Complex128Array( 12 );
	const T = new Complex128Array( 6 );
	const C = new Complex128Array( 16 );
	assert.throws( function bad1() {
		zgemlqt( 'left', 'no-transpose', -1, 4, 3, 2, V, 1, 3, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	}, RangeError );
	assert.throws( function bad2() {
		zgemlqt( 'left', 'no-transpose', 4, -1, 3, 2, V, 1, 3, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	}, RangeError );
	assert.throws( function bad3() {
		zgemlqt( 'left', 'no-transpose', 4, 4, -1, 2, V, 1, 3, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	}, RangeError );
});

test( 'zgemlqt: validator rejects invalid mb', function t() {
	const WORK = new Complex128Array( 8 );
	const V = new Complex128Array( 12 );
	const T = new Complex128Array( 6 );
	const C = new Complex128Array( 16 );
	assert.throws( function bad() {
		zgemlqt( 'left', 'no-transpose', 4, 4, 3, 0, V, 1, 3, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	}, RangeError );
	assert.throws( function bad2() {
		zgemlqt( 'left', 'no-transpose', 4, 4, 3, 5, V, 1, 3, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	}, RangeError );
});

test( 'zgemlqt: validator rejects K > Q', function t() {
	const WORK = new Complex128Array( 8 );
	const V = new Complex128Array( 12 );
	const T = new Complex128Array( 6 );
	const C = new Complex128Array( 16 );
	assert.throws( function bad1() {
		zgemlqt( 'left', 'no-transpose', 2, 4, 3, 2, V, 1, 3, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	}, RangeError );
	assert.throws( function bad2() {
		zgemlqt( 'right', 'no-transpose', 4, 2, 3, 2, V, 1, 3, 0, T, 1, 2, 0, C, 1, 4, 0, WORK, 1, 0 );
	}, RangeError );
});

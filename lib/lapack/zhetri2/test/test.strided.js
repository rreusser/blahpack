/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax */

// MODULES //

import path from 'node:path';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { format } from '../../../util.js';
import { EXACT } from '../../../../test/harness/exact.js';
import zhetri2 from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' ); // eslint-disable-line max-len
const rawLines = readFileSync( path.join( fixtureDir, 'zhetri2.jsonl' ), 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
const FIXTURES = rawLines.map( function parse( line ) {
	return JSON.parse( line );
});

// The Fortran test uses NMAX=40 for the leading dimension and prints columns with stride 2*NMAX doubles.
const FIXTURE_LDA = 40;

// The blocked-path fixtures (`N > ILAENV( 1, 'ZHETRF', ... ) = 64`) use a separate `NBIG=70` leading dimension.
const BIG_LDA = 70;


// FUNCTIONS //

/**
* Finds a fixture by name.
*
* @private
* @param {string} name - test case name
* @throws {Error} fixture not found
* @returns {Object} fixture entry
*/
function findCase( name ) {
	let i;
	for ( i = 0; i < FIXTURES.length; i++ ) {
		if ( FIXTURES[ i ].name === name ) {
			return FIXTURES[ i ];
		}
	}
	throw new Error( format( 'fixture not found: %s', name ) );
}

/**
* Converts a Fortran 1-based IPIV array into the JS convention used by `zhetrf`/`zhetri`/`zhetri2`: non-negative `0`-based indices for `1x1` blocks and bitwise-NOT-encoded indices for `2x2` blocks (which happens automatically since Fortran's negative encoding `-p` and JS's `~(p-1) = -p` agree).
*
* @private
* @param {Array<number>} ipivF - Fortran 1-based pivot array
* @returns {Int32Array} JS-convention pivot array
*/
function convertIpiv( ipivF ) {
	let i;
	const out = new Int32Array( ipivF.length );
	for ( i = 0; i < ipivF.length; i++ ) {
		if ( ipivF[ i ] > 0 ) {
			out[ i ] = ipivF[ i ] - 1;
		} else {
			out[ i ] = ipivF[ i ];
		}
	}
	return out;
}

/**
* Builds a Complex128Array from a flat real-interleaved Fortran column-major buffer (LDA=FIXTURE_LDA, complex elements).
*
* @private
* @param {Array<number>} aReals - real-interleaved buffer of length `2 * FIXTURE_LDA * N`
* @param {NonNegativeInteger} N - matrix order
* @param {PositiveInteger} lda - leading dimension of the fixture buffer
* @returns {Complex128Array} complex matrix view
*/
function buildA( aReals, N, lda ) {
	let i;
	const arr = new Complex128Array( lda * N );
	const buf = new Float64Array( arr.buffer, arr.byteOffset, arr.length * 2 );
	for ( i = 0; i < aReals.length; i++ ) {
		buf[ i ] = aReals[ i ];
	}
	return arr;
}

/**
* Returns a Float64Array view over a Complex128Array.
*
* @private
* @param {Complex128Array} cmplxArr - complex array
* @returns {Float64Array} interleaved view
*/
function viewBuf( cmplxArr ) {
	return new Float64Array( cmplxArr.buffer, cmplxArr.byteOffset, cmplxArr.length * 2 );
}

/**
* Asserts approximate scalar equality.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, format( '%s: expected %s, got %s', msg, expected, actual ) ); // eslint-disable-line max-len
}

/**
* Asserts Hermitian-triangle equality, bit for bit (signed zeros included), between two flat Fortran column-major buffers (real-interleaved, complex elements with stride `lda`).
*
* @private
* @param {Float64Array} actual - computed buffer
* @param {Array<number>} expected - reference buffer
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order
* @param {string} msg - assertion message
* @param {PositiveInteger} lda - leading dimension of both buffers
*/
function assertTriangleEqual( actual, expected, uplo, N, msg, lda ) {
	let idx, i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = ( uplo === 'upper' ) ? 0 : j; i < ( ( uplo === 'upper' ) ? j + 1 : N ); i++ ) {
			idx = 2 * ( i + ( j * lda ) );
			assert.ok( Object.is( actual[ idx ], expected[ idx ] ), format( '%s.re[%d,%d]: expected %s, got %s', msg, i, j, expected[ idx ], actual[ idx ] ) ); // eslint-disable-line max-len
			assert.ok( Object.is( actual[ idx + 1 ], expected[ idx + 1 ] ), format( '%s.im[%d,%d]: expected %s, got %s', msg, i, j, expected[ idx + 1 ], actual[ idx + 1 ] ) ); // eslint-disable-line max-len
		}
	}
}

/**
* Asserts Hermitian-triangle equality between two flat Fortran column-major buffers (real-interleaved, complex elements with stride FIXTURE_LDA).
*
* @private
* @param {Float64Array} actual - computed buffer
* @param {Array<number>} expected - reference buffer
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order
* @param {number} tol - tolerance
* @param {string} msg - assertion message
* @param {PositiveInteger} lda - leading dimension of both buffers
*/
function assertTriangleClose( actual, expected, uplo, N, tol, msg, lda ) {
	const entries = [];
	let scale, idx, i, j, k;
	for ( j = 0; j < N; j++ ) {
		for ( i = ( uplo === 'upper' ) ? 0 : j; i < ( ( uplo === 'upper' ) ? j + 1 : N ); i++ ) {
			entries.push( [ i, j ] );
		}
	}

	// Normwise over the triangle: the 70x70 case takes ztrtri's blocked path, whose ztrsm (right, lower, no-transpose) branch keeps its tiled order in the default mode (ticket 0133), so entries at rounding level can differ from the reference by rounding, which only the triangle's scale can judge.
	scale = 0.0;
	for ( k = 0; k < entries.length; k++ ) {
		idx = 2 * ( entries[ k ][ 0 ] + ( entries[ k ][ 1 ] * lda ) );
		scale = Math.max( scale, Math.abs( expected[ idx ] ), Math.abs( expected[ idx + 1 ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( k = 0; k < entries.length; k++ ) {
		i = entries[ k ][ 0 ];
		j = entries[ k ][ 1 ];
		idx = 2 * ( i + ( j * lda ) );
		assert.ok( Math.abs( actual[ idx ] - expected[ idx ] ) / scale <= tol, format( '%s.re[%d,%d]: expected %s, got %s', msg, i, j, expected[ idx ], actual[ idx ] ) ); // eslint-disable-line max-len
		assert.ok( Math.abs( actual[ idx + 1 ] - expected[ idx + 1 ] ) / scale <= tol, format( '%s.im[%d,%d]: expected %s, got %s', msg, i, j, expected[ idx + 1 ], actual[ idx + 1 ] ) ); // eslint-disable-line max-len
	}
}

/**
* Runs a fixture-driven test case.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order
* @param {NonNegativeInteger} lwork - work buffer length in complex elements
* @param {string} caseName - fixture name
* @param {PositiveInteger} [lda=FIXTURE_LDA] - leading dimension of the fixture buffers
*/
function runFixture( uplo, N, lwork, caseName, lda ) {
	lda = lda || FIXTURE_LDA;

	const tc = findCase( caseName );

	const A = buildA( tc.a_factored, N, lda );
	const ipiv = convertIpiv( tc.ipiv );
	const work = new Complex128Array( lwork );

	const info = zhetri2( uplo, N, A, 1, lda, 0, ipiv, 1, 0, work, 1, 0 );

	assert.equal( info, tc.info, caseName + ':info' );
	const buf = viewBuf( A );

	// Above N = 64 (ILAENV's block size) the lower inverse takes ZTRTRI's blocked path, whose ZTRSM (right, lower, no-transpose) keeps its tiled summation order in the default mode (ticket 0133); everything else matches the reference bit for bit, and that one in the reference-exact mode:
	if ( uplo === 'lower' && N > 64 && !EXACT ) {
		assertTriangleClose( buf, tc.a_inv, uplo, N, 1e-10, caseName, lda );
	} else {
		assertTriangleEqual( buf, tc.a_inv, uplo, N, caseName, lda );
	}
}


// TESTS //

test( 'zhetri2: 4x4 upper definite (1x1 pivots, dispatches to zhetri)', function t() {
	runFixture( 'upper', 4, 4, '4x4_upper_def' );
});

test( 'zhetri2: 4x4 lower definite (1x1 pivots, dispatches to zhetri)', function t() {
	runFixture( 'lower', 4, 4, '4x4_lower_def' );
});

test( 'zhetri2: 4x4 upper indefinite (2x2 pivots, dispatches to zhetri)', function t() {
	runFixture( 'upper', 4, 4, '4x4_upper_indef' );
});

test( 'zhetri2: 4x4 lower indefinite (2x2 pivots, dispatches to zhetri)', function t() {
	runFixture( 'lower', 4, 4, '4x4_lower_indef' );
});

test( 'zhetri2: 5x5 lower mixed pivots (dispatches to zhetri)', function t() {
	runFixture( 'lower', 5, 5, '5x5_lower_mixed' );
});

test( 'zhetri2: 40x40 upper definite (N <= ILAENV( 1, \'ZHETRF\' ) = 64, dispatches to zhetri)', function t() {
	runFixture( 'upper', 40, 40, '40x40_upper_blocked' );
});

test( 'zhetri2: 40x40 takes the reference\'s unblocked path (WORK past N is untouched)', function t() {
	let i;
	const tc = findCase( '40x40_upper_blocked' );
	const A = buildA( tc.a_factored, 40, FIXTURE_LDA );
	const ipiv = convertIpiv( tc.ipiv );

	// Sized for the old NBMAX=32 blocked path, and NaN-poisoned: the reference's NBMAX=64 >= N dispatches to zhetri, which uses only N elements.
	const work = new Complex128Array( ( 40 + 33 ) * 35 );
	const wbuf = viewBuf( work );
	for ( i = 0; i < wbuf.length; i++ ) {
		wbuf[ i ] = NaN;
	}
	const info = zhetri2( 'upper', 40, A, 1, FIXTURE_LDA, 0, ipiv, 1, 0, work, 1, 0 );
	assert.equal( info, 0, 'info' );
	for ( i = 2 * 40; i < wbuf.length; i++ ) {
		assert.ok( Number.isNaN( wbuf[ i ] ), format( 'WORK[%d] untouched', i ) );
	}
	assertTriangleEqual( viewBuf( A ), tc.a_inv, 'upper', 40, 'a_inv', FIXTURE_LDA );
});

test( 'zhetri2: 70x70 upper definite, blocked path (N > ILAENV( 1, \'ZHETRF\' ) = 64, dispatches to zhetri2x)', function t() {
	runFixture( 'upper', 70, ( 70 + 64 + 1 ) * ( 64 + 3 ), '70x70_upper_blocked', BIG_LDA );
});

test( 'zhetri2: 70x70 lower indefinite (2x2 pivots), blocked path (dispatches to zhetri2x)', function t() {
	runFixture( 'lower', 70, ( 70 + 64 + 1 ) * ( 64 + 3 ), '70x70_lower_indef_blocked', BIG_LDA );
});

test( 'zhetri2: throws RangeError when WORK is smaller than the reference\'s blocked MINSIZE', function t() {
	assert.throws( function throws() {
		zhetri2( 'upper', 70, new Complex128Array( 70 * 70 ), 1, 70, 0, new Int32Array( 70 ), 1, 0, new Complex128Array( ( ( 70 + 64 + 1 ) * ( 64 + 3 ) ) - 1 ), 1, 0 );
	}, RangeError );
});

test( 'zhetri2: N=1 lower (trivial)', function t() {
	const tc = findCase( 'n_one_lower' );
	const arr = new Complex128Array( FIXTURE_LDA * 1 );
	const buf = new Float64Array( arr.buffer, arr.byteOffset, arr.length * 2 );
	buf[ 0 ] = 5.0;
	buf[ 1 ] = 0.0;
	const ipiv = new Int32Array( [ 0 ] );
	const work = new Complex128Array( 1 );
	const info = zhetri2( 'lower', 1, arr, 1, FIXTURE_LDA, 0, ipiv, 1, 0, work, 1, 0 );
	assert.equal( info, tc.info, 'info' );
	assertClose( buf[ 0 ], tc.a_inv[ 0 ], 1e-14, 'a_inv.re[0,0]' );
	assertClose( buf[ 1 ], tc.a_inv[ 1 ], 1e-14, 'a_inv.im[0,0]' );
});

test( 'zhetri2: N=0 quick return', function t() {
	const tc = findCase( 'n_zero' );
	const A = new Complex128Array( 1 );
	const ipiv = new Int32Array( 1 );
	const work = new Complex128Array( 1 );
	const info = zhetri2( 'lower', 0, A, 1, 1, 0, ipiv, 1, 0, work, 1, 0 );
	assert.equal( info, tc.info, 'info zero on N=0' );
});

test( 'zhetri2: throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		zhetri2( 'bogus', 1, new Complex128Array( 1 ), 1, 1, 0, new Int32Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 0 );
	}, TypeError );
});

test( 'zhetri2: throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zhetri2( 'upper', -1, new Complex128Array( 1 ), 1, 1, 0, new Int32Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 0 );
	}, RangeError );
});

test( 'zhetri2: singular D returns positive info', function t() {
	// Construct a 2x2 case where D(1,1) = 0 with a 1x1 pivot encoded; dispatches to zhetri.

	const arr = new Complex128Array( 2 * 2 );
	const buf = new Float64Array( arr.buffer, arr.byteOffset, arr.length * 2 );

	// A is 2x2 lower with A(0,0) = 0 and a 1x1 pivot.
	buf[ 0 ] = 0.0; // A(0,0).re
	buf[ 1 ] = 0.0; // A(0,0).im
	buf[ 2 ] = 1.0; // A(1,0).re
	buf[ 3 ] = 0.0; // A(1,0).im
	buf[ 4 ] = 0.0; // A(0,1).re
	buf[ 5 ] = 0.0; // A(0,1).im
	buf[ 6 ] = 2.0; // A(1,1).re
	buf[ 7 ] = 0.0; // A(1,1).im
	const ipiv = new Int32Array( [ 0, 1 ] );
	const work = new Complex128Array( 2 );
	const info = zhetri2( 'lower', 2, arr, 1, 2, 0, ipiv, 1, 0, work, 1, 0 );
	assert.equal( info, 1, 'info > 0 when D(1,1)=0' );
});

test( 'zhetri2: throws RangeError when WORK is missing (N > 0)', function t() {
	assert.throws( function fn() {
		zhetri2( 'upper', 2, new Complex128Array( 4 ), 1, 2, 0, new Int32Array( 2 ), 1, 0, null, 1, 0 );
	}, RangeError );
});

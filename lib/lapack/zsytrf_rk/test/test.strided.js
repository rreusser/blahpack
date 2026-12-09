/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-lines */

// MODULES //

import test from 'node:test';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zsytrfrk from './../lib/strided.js';
import zsytrs3 from './../../zsytrs_3/lib/strided.js';
import battery from './fixtures/battery.json' with { type: 'json' };


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'zsytrf_rk.jsonl' ), 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
const FIXTURES = lines.map( function parse( line ) {
	return JSON.parse( line );
});


// FUNCTIONS //

/**
* Finds a test case fixture by name.
*
* @private
* @param {string} name - test case name
* @returns {Object} fixture object
*/
function findCase( name ) {
	let i;
	for ( i = 0; i < FIXTURES.length; i += 1 ) {
		if ( FIXTURES[ i ].name === name ) {
			return FIXTURES[ i ];
		}
	}
	return null;
}

/**
* Asserts two arrays agree normwise (error relative to the largest expected magnitude).
*
* ## Notes
*
* -   The blocked cases build their input with `Math.sin` and `Math.cos`, which differ in the last bit from gfortran's SIN and COS (ticket 0162) for some arguments, so the input, and with it the factor, differs from the reference's in the last bits; only the array's scale can judge the factor's small entries. Given the reference's exact input, the factor matches the reference bit for bit.
*
* @private
* @param {ArrayLikeObject} actual - actual array
* @param {ArrayLikeObject} expected - expected array
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	scale = 0.0;
	for ( i = 0; i < expected.length; i += 1 ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i += 1 ) {
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) / scale <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
	}
}

/**
* Converts Fortran 1-based IPIV to 0-based JS IPIV. Negative entries (2x2 pivots) keep their bitwise-NOT-encoded numeric value (Fortran `-p` and JS `~(p-1)` are the same integer).
*
* @private
* @param {ArrayLikeObject} fipiv - Fortran IPIV array
* @returns {Array} 0-based JS IPIV array
*/
function convertIPIV( fipiv ) {
	const out = [];
	let i;
	for ( i = 0; i < fipiv.length; i += 1 ) {
		if ( fipiv[ i ] > 0 ) {
			out.push( fipiv[ i ] - 1 );
		} else {
			out.push( fipiv[ i ] );
		}
	}
	return out;
}

/**
* Converts a typed array to a plain array.
*
* @private
* @param {TypedArray} arr - input typed array
* @returns {Array} plain array
*/
function toArray( arr ) {
	const out = [];
	let i;
	for ( i = 0; i < arr.length; i += 1 ) {
		out.push( arr[ i ] );
	}
	return out;
}

/**
* Builds the 50x50 Fortran fixture input: lower triangle filled with sin/cos, diagonal boosted (complex).
*
* @private
* @returns {Complex128Array} input matrix (column-major, lower triangle)
*/
function build50Lower() {
	let idx, i, j;
	const A = new Complex128Array( 50 * 50 );
	const v = reinterpret( A, 0 );
	for ( j = 1; j <= 50; j += 1 ) {
		for ( i = j; i <= 50; i += 1 ) {
			idx = ( ( ( j - 1 ) * 50 ) + ( i - 1 ) ) * 2;
			v[ idx ] = ( Math.sin( i * 0.7 ) * Math.cos( j * 0.3 ) ) + ( 0.5 * Math.sin( ( i + j ) * 0.13 ) ); // eslint-disable-line max-len
			v[ idx + 1 ] = ( 0.2 * Math.cos( i * 0.4 ) ) - ( 0.1 * Math.sin( j * 0.5 ) ); // eslint-disable-line max-len
		}
		idx = ( ( ( j - 1 ) * 50 ) + ( j - 1 ) ) * 2;
		v[ idx ] = 50.0 + ( j * 0.1 );
		v[ idx + 1 ] = 0.05 * j;
	}
	return A;
}

/**
* Builds the 50x50 Fortran fixture input: upper triangle filled with sin/cos, diagonal boosted (complex).
*
* @private
* @returns {Complex128Array} input matrix (column-major, upper triangle)
*/
function build50Upper() {
	let idx, i, j;
	const A = new Complex128Array( 50 * 50 );
	const v = reinterpret( A, 0 );
	for ( j = 1; j <= 50; j += 1 ) {
		for ( i = 1; i <= j; i += 1 ) {
			idx = ( ( ( j - 1 ) * 50 ) + ( i - 1 ) ) * 2;
			v[ idx ] = ( Math.sin( i * 0.7 ) * Math.cos( j * 0.3 ) ) + ( 0.5 * Math.sin( ( i + j ) * 0.13 ) ); // eslint-disable-line max-len
			v[ idx + 1 ] = ( 0.2 * Math.cos( i * 0.4 ) ) - ( 0.1 * Math.sin( j * 0.5 ) ); // eslint-disable-line max-len
		}
		idx = ( ( ( j - 1 ) * 50 ) + ( j - 1 ) ) * 2;
		v[ idx ] = 50.0 + ( j * 0.1 );
		v[ idx + 1 ] = 0.05 * j;
	}
	return A;
}

/**
* Builds the 33x33 Fortran fixture input: lower triangle filled with sin/cos, diagonal boosted (complex).
*
* @private
* @returns {Complex128Array} input matrix (column-major, lower triangle)
*/
function build33Lower() {
	let idx, i, j;
	const A = new Complex128Array( 33 * 33 );
	const v = reinterpret( A, 0 );
	for ( j = 1; j <= 33; j += 1 ) {
		for ( i = j; i <= 33; i += 1 ) {
			idx = ( ( ( j - 1 ) * 33 ) + ( i - 1 ) ) * 2;
			v[ idx ] = ( Math.sin( i * 1.1 ) * Math.cos( j * 0.5 ) ) + ( 0.3 * Math.sin( i * j * 0.07 ) ); // eslint-disable-line max-len
			v[ idx + 1 ] = ( 0.15 * Math.cos( ( i + j ) * 0.2 ) ) - ( 0.07 * Math.sin( i * 0.6 ) ); // eslint-disable-line max-len
		}
		idx = ( ( ( j - 1 ) * 33 ) + ( j - 1 ) ) * 2;
		v[ idx ] = 33.0 + ( j * 0.05 );
		v[ idx + 1 ] = 0.04 * j;
	}
	return A;
}

/**
* Builds the 33x33 Fortran fixture input: upper triangle filled with sin/cos, diagonal boosted (complex).
*
* @private
* @returns {Complex128Array} input matrix (column-major, upper triangle)
*/
function build33Upper() {
	let idx, i, j;
	const A = new Complex128Array( 33 * 33 );
	const v = reinterpret( A, 0 );
	for ( j = 1; j <= 33; j += 1 ) {
		for ( i = 1; i <= j; i += 1 ) {
			idx = ( ( ( j - 1 ) * 33 ) + ( i - 1 ) ) * 2;
			v[ idx ] = ( Math.sin( i * 1.1 ) * Math.cos( j * 0.5 ) ) + ( 0.3 * Math.sin( i * j * 0.07 ) ); // eslint-disable-line max-len
			v[ idx + 1 ] = ( 0.15 * Math.cos( ( i + j ) * 0.2 ) ) - ( 0.07 * Math.sin( i * 0.6 ) ); // eslint-disable-line max-len
		}
		idx = ( ( ( j - 1 ) * 33 ) + ( j - 1 ) ) * 2;
		v[ idx ] = 33.0 + ( j * 0.05 );
		v[ idx + 1 ] = 0.04 * j;
	}
	return A;
}

/**
* Runs a single factorization test case against its fixture.
*
* @private
* @param {string} caseName - fixture case name
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - matrix order
* @param {Complex128Array} A - input matrix (column-major)
* @param {number} [tol] - normwise tolerance for an input built with `Math.sin` and `Math.cos`; without it, the outputs must match the reference bit for bit
*/
function runCase( caseName, uplo, N, A, tol ) {
	const ipiv = new Int32Array( N );
	const e = new Complex128Array( N );
	const tc = findCase( caseName );
	const info = zsytrfrk( uplo, N, A, 1, N, 0, e, 1, 0, ipiv, 1, 0, new Complex128Array( 2000 ), 1, 0 ); // the fixtures' LWORK, so the block size is the reference's at every N
	const av = reinterpret( A, 0 );
	const ev = reinterpret( e, 0 );
	if ( tol === void 0 ) {
		assert.deepStrictEqual( Array.from( av ), tc.a, caseName + ': a' );
		assert.deepStrictEqual( Array.from( ev ), tc.e, caseName + ': e' );
	} else {
		assertArrayClose( av, tc.a, tol, caseName + ': a' );
		assertArrayClose( ev, tc.e, tol, caseName + ': e' );
	}
	assert.equal( info, tc.info, caseName + ': info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), caseName + ': ipiv' );
}


// TESTS //

test( 'zsytrf_rk: 4x4_lower', function t() {
	const A = new Complex128Array([
		4,
		0.5,
		1,
		2,
		3,
		-1,
		0.5,
		0.5,
		0,
		0,
		5,
		-0.5,
		2,
		1,
		1,
		-2,
		0,
		0,
		0,
		0,
		7,
		1,
		3,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		6,
		-1
	]);
	runCase( '4x4_lower', 'lower', 4, A );
});

test( 'zsytrf_rk: 4x4_upper', function t() {
	const A = new Complex128Array([
		4,
		0.5,
		0,
		0,
		0,
		0,
		0,
		0,
		1,
		2,
		5,
		-0.5,
		0,
		0,
		0,
		0,
		3,
		-1,
		2,
		1,
		7,
		1,
		0,
		0,
		0.5,
		0.5,
		1,
		-2,
		3,
		0,
		6,
		-1
	]);
	runCase( '4x4_upper', 'upper', 4, A );
});

test( 'zsytrf_rk: 4x4_indef_lower (forces 2x2 pivots)', function t() {
	const A = new Complex128Array([
		0,
		0,
		1,
		1,
		2,
		-1,
		3,
		0.5,
		0,
		0,
		0,
		0,
		4,
		2,
		5,
		-1,
		0,
		0,
		0,
		0,
		0,
		0,
		6,
		1.5,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0
	]);
	runCase( '4x4_indef_lower', 'lower', 4, A );
});

test( 'zsytrf_rk: 4x4_indef_upper (forces 2x2 pivots)', function t() {
	const A = new Complex128Array([
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		1,
		1,
		0,
		0,
		0,
		0,
		0,
		0,
		2,
		-1,
		4,
		2,
		0,
		0,
		0,
		0,
		3,
		0.5,
		5,
		-1,
		6,
		1.5,
		0,
		0
	]);
	runCase( '4x4_indef_upper', 'upper', 4, A );
});

test( 'zsytrf_rk: n=0 quick return', function t() {
	const ipiv = new Int32Array( 0 );
	const e = new Complex128Array( 0 );
	const A = new Complex128Array( 0 );
	const info = zsytrfrk( 'lower', 0, A, 1, 1, 0, e, 1, 0, ipiv, 1, 0, new Complex128Array( 1 ), 1, 0 );
	assert.equal( info, 0, 'info' );
});

test( 'zsytrf_rk: n=1', function t() {
	const A = new Complex128Array( [ 7, 2 ] );
	runCase( 'n_one', 'lower', 1, A );
});

test( 'zsytrf_rk: singular_lower (info > 0)', function t() {
	const A = new Complex128Array( [ 0, 0, 0, 0, 0, 0, 0, 0 ] );
	runCase( 'singular_lower', 'lower', 2, A );
});

test( 'zsytrf_rk: 5x5_lower (1x1 + 2x2 pivots)', function t() {
	const A = new Complex128Array([
		4,
		0.2,
		1,
		-0.3,
		-2,
		0.1,
		0.5,
		0,
		1.5,
		0.2,
		0,
		0,
		-3,
		0.5,
		1,
		0.4,
		2,
		-0.1,
		0,
		0.3,
		0,
		0,
		0,
		0,
		5,
		-0.2,
		-1,
		0.3,
		0.5,
		0.1,
		0,
		0,
		0,
		0,
		0,
		0,
		2,
		0.5,
		1,
		-0.1,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		-4,
		0
	]);
	runCase( '5x5_lower', 'lower', 5, A );
});

test( 'zsytrf_rk: 5x5_upper (1x1 + 2x2 pivots)', function t() {
	const A = new Complex128Array([
		4,
		0.2,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		0,
		1,
		-0.3,
		-3,
		0.5,
		0,
		0,
		0,
		0,
		0,
		0,
		-2,
		0.1,
		1,
		0.4,
		5,
		-0.2,
		0,
		0,
		0,
		0,
		0.5,
		0,
		2,
		-0.1,
		-1,
		0.3,
		2,
		0.5,
		0,
		0,
		1.5,
		0.2,
		0,
		0.3,
		0.5,
		0.1,
		1,
		-0.1,
		-4,
		0
	]);
	runCase( '5x5_upper', 'upper', 5, A );
});

test( 'zsytrf_rk: 50x50_lower_blocked (LWORK = 2000, as in the fixture, shrinks NB to 40: the blocked zlasyf_rk path, as in the reference)', function t() {
	runCase( '50x50_lower_blocked', 'lower', 50, build50Lower(), 1e-11 );
});

test( 'zsytrf_rk: 50x50_upper_blocked (LWORK = 2000, as in the fixture, shrinks NB to 40: the blocked zlasyf_rk path, as in the reference)', function t() {
	runCase( '50x50_upper_blocked', 'upper', 50, build50Upper(), 1e-11 );
});

test( 'zsytrf_rk: 33x33_lower_blocked (N < NB = 64: unblocked, as in the reference)', function t() {
	runCase( '33x33_lower_blocked', 'lower', 33, build33Lower(), 1e-11 );
});

test( 'zsytrf_rk: 33x33_upper_blocked (N < NB = 64: unblocked, as in the reference)', function t() {
	runCase( '33x33_upper_blocked', 'upper', 33, build33Upper(), 1e-11 );
});

test( 'zsytrf_rk: throws RangeError when WORK is null', function t() {
	const N = 33;
	assert.throws( function throws() {
		zsytrfrk( 'lower', N, new Complex128Array( N * N ), 1, N, 0, new Complex128Array( N ), 1, 0, new Int32Array( N ), 1, 0, null, 1, 0 );
	}, RangeError );
});

test( 'zsytrf_rk: throws RangeError when WORK is too short from its offset (below the minimum of 1)', function t() {
	const N = 33;
	assert.throws( function throws() {
		zsytrfrk( 'upper', N, new Complex128Array( N * N ), 1, N, 0, new Complex128Array( N ), 1, 0, new Int32Array( N ), 1, 0, new Complex128Array( 1 ), 1, 1 );
	}, RangeError );
});

test( 'zsytrf_rk: throws RangeError for non-unit strideWork', function t() {
	const N = 2;
	assert.throws( function throws() {
		zsytrfrk( 'lower', N, new Complex128Array( [ 4.0, 0.0, 1.0, 0.5, 1.0, 0.5, 3.0, 0.0 ] ), 1, N, 0, new Complex128Array( N ), 1, 0, new Int32Array( N ), 1, 0, new Complex128Array( N ), 2, 0 );
	}, RangeError );
});


// WORKSPACE REGRESSION (ticket 0100) //

/**
* Builds a dense indefinite symmetric test matrix (column-major, both triangles filled).
*
* ## Notes
*
* -   The matrix needs heavy rook pivoting (many 2x2 pivots with `p != k`), so the blocked path exercises the panel kernel's copy of column K into column P (ticket 0102).
*
* @private
* @param {NonNegativeInteger} N - order
* @returns {Complex128Array} matrix
*/
function wsMatrix( N ) {
	const A = new Complex128Array( N * N );
	const v = reinterpret( A, 0 );
	let idx, i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = 2 * ( i + ( j * N ) );
			v[ idx ] = Math.sin( ( ( i + 1 ) * ( j + 1 ) ) + i + j );
			v[ idx + 1 ] = Math.cos( ( i * j ) + i + j );
		}
	}
	return A;
}

/**
* Returns the normwise relative residual `||A*x - b|| / ( ||A|| * ||x|| )` (infinity norms) for a full column-major `A`.
*
* @private
* @param {Float64Array} a - matrix (real view)
* @param {Float64Array} x - solution (real view)
* @param {Float64Array} b - right-hand side (real view)
* @param {NonNegativeInteger} N - order
* @returns {number} relative residual
*/
function wsResidual( a, x, b, N ) {
	let rr, ri, xm, am, rm, s, i, j, k;
	rm = 0.0;
	xm = 0.0;
	am = 0.0;
	for ( i = 0; i < N; i++ ) {
		rr = -b[ 2 * i ];
		ri = -b[ ( 2 * i ) + 1 ];
		s = 0.0;
		for ( j = 0; j < N; j++ ) {
			k = 2 * ( i + ( j * N ) );
			rr += ( a[ k ] * x[ 2 * j ] ) - ( a[ k + 1 ] * x[ ( 2 * j ) + 1 ] );
			ri += ( a[ k ] * x[ ( 2 * j ) + 1 ] ) + ( a[ k + 1 ] * x[ 2 * j ] );
			s += Math.abs( a[ k ] ) + Math.abs( a[ k + 1 ] );
		}
		am = Math.max( am, s );
		rm = Math.max( rm, Math.abs( rr ) + Math.abs( ri ) );
		xm = Math.max( xm, Math.abs( x[ 2 * i ] ) + Math.abs( x[ ( 2 * i ) + 1 ] ) );
	}
	return rm / ( am * xm );
}

/**
* Factors the test matrix with a WORK of the given length, solves `A*x = b` with the matching solver, and returns the solution and its residual.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order
* @param {PositiveInteger} lwork - WORK length
* @returns {Object} solution (real view), relative residual, and the (real view of the) NaN-poisoned WORK after the factorization
*/
function wsSolve( uplo, N, lwork ) {
	const A0 = wsMatrix( N );
	const a = reinterpret( A0, 0 );
	const A = new Complex128Array( a );
	const B = new Complex128Array( N );
	const b = reinterpret( B, 0 );
	const e = new Complex128Array( N );
	const ipiv = new Int32Array( N );
	let info, b0, W, w, i;
	for ( i = 0; i < N; i++ ) {
		b[ 2 * i ] = 1.0 + ( i / N );
		b[ ( 2 * i ) + 1 ] = 0.5 - ( i / N );
	}
	b0 = b.slice();
	W = new Complex128Array( lwork );
	w = reinterpret( W, 0 );
	for ( i = 0; i < w.length; i++ ) {
		w[ i ] = NaN; // poisoned: a read of unwritten WORK would spoil the solution
	}
	info = zsytrfrk( uplo, N, A, 1, N, 0, e, 1, 0, ipiv, 1, 0, W, 1, 0 );
	assert.equal( info, 0, 'info' );
	zsytrs3( uplo, N, 1, A, 1, N, 0, e, 1, 0, ipiv, 1, 0, B, 1, N, 0 );
	return {
		'x': b,
		'residual': wsResidual( a, b, b0, N ),
		'work': w
	};
}

/**
* Asserts that a WORK of length `lwork` gives a solution with a small residual that agrees with the optimal-WORK solution.
*
* @private
* @param {NonNegativeInteger} N - order
* @param {PositiveInteger} lwork - WORK length
*/
function wsCompare( N, lwork ) {
	const uplos = [ 'upper', 'lower' ];
	let opt, got, d, s, u, i;
	for ( u = 0; u < uplos.length; u++ ) {
		opt = wsSolve( uplos[ u ], N, N * 64 );
		got = wsSolve( uplos[ u ], N, lwork );
		assert.ok( opt.residual < 1e-11, uplos[ u ] + ': optimal-WORK residual ' + opt.residual );
		assert.ok( got.residual < 1e-11, uplos[ u ] + ': lwork=' + lwork + ' residual ' + got.residual );
		d = 0.0;
		s = 0.0;
		for ( i = 0; i < 2 * N; i++ ) {
			d = Math.max( d, Math.abs( got.x[ i ] - opt.x[ i ] ) );
			s = Math.max( s, Math.abs( opt.x[ i ] ) );
		}
		assert.ok( d / s < 1e-8, uplos[ u ] + ': solution differs from the optimal-WORK one by ' + ( d / s ) );
	}
}

test( 'zsytrf_rk: WORK of the reference minimum (1) past the blocking threshold falls back to the unblocked path (N = 70)', function t() {
	wsCompare( 70, 1 );
});

test( 'zsytrf_rk: an intermediate WORK (N*8) past the blocking threshold shrinks the block size (N = 70)', function t() {
	wsCompare( 70, 70 * 8 );
});

test( 'zsytrf_rk: a WORK just below the optimum (N*64 - 1) shrinks the block size to 63 (N = 70)', function t() {
	wsCompare( 70, ( 70 * 64 ) - 1 );
});

/**
* Asserts that factoring the test matrix with a NaN-poisoned WORK of length `lwork` takes the unblocked path: the unblocked kernel uses no workspace, so WORK is left untouched, and the solution's residual is small.
*
* @private
* @param {NonNegativeInteger} N - order
* @param {PositiveInteger} lwork - WORK length
*/
function wsUntouched( N, lwork ) {
	const uplos = [ 'upper', 'lower' ];
	let got, u, i;
	for ( u = 0; u < uplos.length; u++ ) {
		got = wsSolve( uplos[ u ], N, lwork );
		assert.ok( got.residual < 1e-11, uplos[ u ] + ': residual ' + got.residual );
		for ( i = 0; i < got.work.length; i++ ) {
			assert.ok( Number.isNaN( got.work[ i ] ), uplos[ u ] + ': WORK[ ' + i + ' ] was written' );
		}
	}
}

test( 'zsytrf_rk: between the old block size (32) and the reference NB = ILAENV( 1 ) = 64, the optimal WORK takes the unblocked path, as in the reference, leaving WORK untouched (N = 50)', function t() {
	wsUntouched( 50, 50 * 64 );
});

test( 'zsytrf_rk: a WORK of N*7, below the reference NBMIN = ILAENV( 2 ) = 8, takes the unblocked path, leaving WORK untouched (N = 70)', function t() {
	wsUntouched( 70, 70 * 7 );
});


// REFERENCE BATTERY (ticket 0110) //

// `fixtures/battery.json` holds, for UPLO = 'U' and 'L', N up to 11 with LDA =
// N or more, complex symmetric matrices (random modulus and phase) from
// thirteen families (diagonally dominant, zero diagonal, tiny diagonal,
// log-spread off-diagonals so the rook search loops, one row/column of large
// entries first, in the middle or last, one zero row/column, log-uniform,
// small Gaussian integers with exact ties in CABS1 between different re/im
// splits, every entry below SFMIN, log-uniform around SFMIN, rank one, a tiny
// diagonal with huge off-diagonals, log-uniform over 1e-300..1e300), plus
// cases found by mutating base.js, with the reference outputs A, E, IPIV and
// INFO (`test/fortran/test_zsytrf_rk.f90`; A0, A and E as re/im pairs).
// ILAENV gives NB = 64 and NBMIN = 8, and NB shrinks to LWORK / N only when
// 64 < N, so all of those run the unblocked kernel. The blocked cases (several
// ZLASYF_RK panels, then ZSYTF2_RK) have N = 65 to 70 and LWORK = 8N to 12N;
// with them N = 64 (unblocked whatever LWORK is) and N = 70 with LWORK below
// 8N (unblocked). Their A is too large for the fixture, so it comes from an
// exact formula that `genSym` repeats bit for bit (`fam`, `seed`, `zc`), and
// the reference A is stored as its UPLO triangle (`Ap`). Every case also
// records WUSED, the number of WORK(2:LWORK) entries the call wrote (the
// reference's WORK(1) is the optimal LWORK, which the JS does not report), so
// the path taken is checked exactly. Each case runs three times: column-major with
// the reference's LDA and WORK of exactly LWORK elements (the routine reads its
// length as LWORK), the unused triangle, the rows past N, E, WORK and IPIV
// poisoned, and a distinct poison value in every slot outside the arrays; the
// outputs must match the reference bit for bit and every outside slot must keep
// its value. Then A with a row stride of 2 and a padded column stride, strided
// E and IPIV, WORK at another offset (strided.js takes only a unit WORK
// stride) and nonzero offsets, then A row-major (a column stride of 2 and a
// row stride past the row), each of which must agree with the first run bit for
// bit; there the unused triangle holds finite poison instead of NaN, so a stray
// write through it shows.

const SENTINEL = 4.9896007738368e+291; // 2^969
const TWO_M20 = 9.5367431640625e-7; // 2^-20
const IPIV_POISON = -987654;
const ALPHA = ( 1.0 + Math.sqrt( 17.0 ) ) / 8.0;
const TWO_M530 = Math.pow( 2.0, -530 );

/**
* Returns a battery case's number, or a NaN, from its fixture value.
*
* @private
* @param {*} v - fixture value
* @returns {number} number
*/
function num( v ) {
	return ( v === 'NaN' ) ? NaN : v;
}

/**
* Returns the poison for Float64 slot `idx`: a distinct power-of-two multiple of 2^969, exact for every index used here.
*
* @private
* @param {NonNegativeInteger} idx - slot index
* @returns {number} poison
*/
function sentinel( idx ) {
	return SENTINEL * ( 1.0 + ( idx * TWO_M20 ) );
}

/**
* Rebuilds a blocked case's complex symmetric matrix (N x N, column-major re/im pairs) from the reference's formula: a Park-Miller stream gives two integers in -3..3 per upper-triangle entry, column by column, scaled by family.
*
* @private
* @param {integer} fam - family (1 plain, 2 times 2^e, 3 times 2^-1060, 4 diagonal times ALPHA)
* @param {integer} seed - stream seed
* @param {integer} zc - 1-based zero row/column (0 for none)
* @param {NonNegativeInteger} N - order
* @returns {Float64Array} matrix
*/
function genSym( fam, seed, zc, N ) {
	const S = new Float64Array( 2 * N * N );
	let st = seed;
	let c1;
	let c2;
	let re;
	let im;
	let s;
	let i;
	let j;
	for ( j = 1; j <= N; j++ ) {
		for ( i = 1; i <= j; i++ ) {
			st = ( st * 16807 ) % 2147483647;
			c1 = ( st % 7 ) - 3;
			st = ( st * 16807 ) % 2147483647;
			c2 = ( st % 7 ) - 3;
			re = c1;
			im = c2;
			if ( fam === 2 ) {
				st = ( st * 16807 ) % 2147483647;
				s = Math.pow( 2.0, ( st % 41 ) - 20 );
				re = c1 * s;
				im = c2 * s;
			} else if ( fam === 3 ) {
				re = c1 * TWO_M530 * TWO_M530;
				im = c2 * TWO_M530 * TWO_M530;
			} else if ( fam === 4 && i === j ) {
				re = c1 * ALPHA;
				im = c2 * ALPHA;
			}
			if ( i === zc || j === zc ) {
				re = 0.0;
				im = 0.0;
			}
			S[ 2 * ( ( i - 1 ) + ( ( j - 1 ) * N ) ) ] = re;
			S[ ( 2 * ( ( i - 1 ) + ( ( j - 1 ) * N ) ) ) + 1 ] = im;
			S[ 2 * ( ( j - 1 ) + ( ( i - 1 ) * N ) ) ] = re;
			S[ ( 2 * ( ( j - 1 ) + ( ( i - 1 ) * N ) ) ) + 1 ] = im;
		}
	}
	return S;
}

/**
* Tests whether `(i,j)` lies in the referenced triangle.
*
* @private
* @param {string} uplo - `'U'` or `'L'`
* @param {NonNegativeInteger} i - row
* @param {NonNegativeInteger} j - column
* @returns {boolean} boolean
*/
function inTri( uplo, i, j ) {
	return ( uplo === 'U' ) ? ( i <= j ) : ( i >= j );
}

/**
* Asserts that every Float64 slot of `X` outside `used` kept its poison.
*
* @private
* @param {Float64Array} X - Float64 view
* @param {Set} used - slots the routine may write
* @param {string} msg - message
*/
function assertOutside( X, used, msg ) {
	let idx;
	for ( idx = 0; idx < X.length; idx++ ) {
		if ( !used.has( idx ) ) {
			assert.ok( X[ idx ] === sentinel( idx ), msg + ': slot ' + idx + ' was written' );
		}
	}
}

/**
* Runs one battery case in a given layout and returns its outputs (re/im pairs), asserting that every poisoned slot kept its poison.
*
* @private
* @param {Object} tc - test case
* @param {Object} lay - layout in complex elements (`sA1`, `sA2`, `oA`, `sE`, `oE`, `sP`, `oP`, `sWk`, `oWk`, `pad`, `nanTri`: NaN, rather than finite poison, in the unused triangle)
* @param {string} msg - message
* @returns {Object} outputs (`A` as N*N column-major re/im pairs, `e`, `ipiv`, `info`, `wused`)
*/
function runBattery( tc, lay, msg ) {
	const N = tc.N;
	const S = ( tc.A0 ) ? null : genSym( tc.fam, tc.seed, tc.zc, N );
	const A = new Complex128Array( lay.oA + ( lay.sA1 * N ) + ( lay.sA2 * N ) + lay.pad );
	const E = new Complex128Array( lay.oE + ( lay.sE * N ) + lay.pad );
	const P = new Int32Array( lay.oP + ( lay.sP * N ) + lay.pad );
	const WORK = new Complex128Array( lay.oWk + ( lay.sWk * tc.lwork ) ); // LWORK = floor( ( length - offset ) / stride )
	const Av = reinterpret( A, 0 );
	const Ev = reinterpret( E, 0 );
	const Wv = reinterpret( WORK, 0 );
	const out = {
		'A': [],
		'e': [],
		'ipiv': []
	};
	const inA = new Set();
	const inE = new Set();
	const inW = new Set();
	let idx;
	let i;
	let j;
	let c;
	for ( idx = 0; idx < Av.length; idx++ ) {
		Av[ idx ] = sentinel( idx );
	}
	for ( idx = 0; idx < Ev.length; idx++ ) {
		Ev[ idx ] = sentinel( idx );
	}
	for ( idx = 0; idx < Wv.length; idx++ ) {
		Wv[ idx ] = sentinel( idx );
	}
	for ( i = 0; i < tc.lwork; i++ ) {
		idx = 2 * ( lay.oWk + ( i * lay.sWk ) );
		inW.add( idx );
		inW.add( idx + 1 );
		Wv[ idx ] = NaN;
		Wv[ idx + 1 ] = NaN;
	}
	P.fill( IPIV_POISON - 1 );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = 2 * ( lay.oA + ( i * lay.sA1 ) + ( j * lay.sA2 ) );
			for ( c = 0; c < 2; c++ ) {
				inA.add( idx + c );
				if ( !inTri( tc.uplo, i, j ) ) {
					Av[ idx + c ] = ( lay.nanTri ) ? NaN : -sentinel( idx + c );
				} else if ( S ) {
					Av[ idx + c ] = S[ ( 2 * ( i + ( j * N ) ) ) + c ];
				} else {
					Av[ idx + c ] = num( tc.A0[ ( 2 * ( i + ( j * tc.lda ) ) ) + c ] );
				}
			}
		}
		idx = 2 * ( lay.oE + ( j * lay.sE ) );
		inE.add( idx );
		inE.add( idx + 1 );
		Ev[ idx ] = NaN;
		Ev[ idx + 1 ] = NaN;
		P[ lay.oP + ( j * lay.sP ) ] = IPIV_POISON;
	}
	out.info = zsytrfrk( ( tc.uplo === 'U' ) ? 'upper' : 'lower', N, A, lay.sA1, lay.sA2, lay.oA, E, lay.sE, lay.oE, P, lay.sP, lay.oP, WORK, lay.sWk, lay.oWk ); // eslint-disable-line max-len
	assertOutside( Av, inA, msg + ': A' );
	assertOutside( Ev, inE, msg + ': E' );
	assertOutside( Wv, inW, msg + ': WORK' );
	out.wused = 0;
	for ( i = 1; i < tc.lwork; i++ ) {
		idx = 2 * ( lay.oWk + ( i * lay.sWk ) );
		if ( !Number.isNaN( Wv[ idx ] ) || !Number.isNaN( Wv[ idx + 1 ] ) ) {
			out.wused += 1;
		}
	}
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = 2 * ( lay.oA + ( i * lay.sA1 ) + ( j * lay.sA2 ) );
			for ( c = 0; c < 2; c++ ) {
				if ( inTri( tc.uplo, i, j ) || lay.nanTri ) {
					out.A.push( Av[ idx + c ] );
				} else {
					assert.ok( Av[ idx + c ] === -sentinel( idx + c ), msg + ': unused triangle slot ' + ( idx + c ) + ' was written' );
					out.A.push( NaN );
				}
			}
		}
		idx = 2 * ( lay.oE + ( j * lay.sE ) );
		out.e.push( Ev[ idx ] );
		out.e.push( Ev[ idx + 1 ] );
		out.ipiv.push( P[ lay.oP + ( j * lay.sP ) ] );
	}
	for ( idx = 0; idx < P.length; idx++ ) {
		if ( idx < lay.oP || ( idx - lay.oP ) % lay.sP !== 0 || ( idx - lay.oP ) / lay.sP >= N ) {
			assert.equal( P[ idx ], IPIV_POISON - 1, msg + ': slot ' + idx + ' outside IPIV was written' );
		}
	}
	return out;
}

test( 'zsytrf_rk.strided: reference battery (A, E, IPIV, INFO; blocked and unblocked; poisoned storage; sentinels; layout invariance)', function t() {
	const unit = {
		'sA1': 1,
		'sA2': 0,
		'oA': 0,
		'sE': 1,
		'oE': 0,
		'sP': 1,
		'oP': 0,
		'sWk': 1,
		'oWk': 3,
		'pad': 3,
		'nanTri': true
	};
	const strided = {
		'sA1': 2,
		'sA2': 0,
		'oA': 5,
		'sE': 2,
		'oE': 1,
		'sP': 3,
		'oP': 2,
		'sWk': 1,
		'oWk': 7,
		'pad': 2,
		'nanTri': false
	};
	const rowMajor = {
		'sA1': 0,
		'sA2': 2,
		'oA': 3,
		'sE': 1,
		'oE': 0,
		'sP': 1,
		'oP': 0,
		'sWk': 1,
		'oWk': 2,
		'pad': 2,
		'nanTri': false
	};
	let expected;
	let other;
	let base;
	let tc;
	let p;
	let i;
	let j;
	let k;
	let c;
	assert.ok( battery.length > 0, 'battery is not empty' );
	for ( k = 0; k < battery.length; k++ ) {
		tc = battery[ k ];
		unit.sA2 = tc.lda;
		strided.sA2 = ( 2 * tc.N ) + 5;
		rowMajor.sA1 = ( 2 * tc.N ) + 5;
		base = runBattery( tc, unit, tc.name );
		expected = [];
		p = 0;
		for ( j = 0; j < tc.N; j++ ) {
			for ( i = 0; i < tc.N; i++ ) {
				for ( c = 0; c < 2; c++ ) {
					if ( !inTri( tc.uplo, i, j ) ) {
						expected.push( NaN );
					} else if ( tc.Ap ) {
						expected.push( num( tc.Ap[ p ] ) );
						p += 1;
					} else {
						expected.push( num( tc.A[ ( 2 * ( i + ( j * tc.lda ) ) ) + c ] ) );
					}
				}
			}
		}
		assert.equal( base.info, tc.info, tc.name + ': info' );
		assert.equal( base.wused, tc.wused, tc.name + ': WORK entries written' );
		assert.deepStrictEqual( base.ipiv, convertIPIV( tc.ipiv ), tc.name + ': IPIV' );
		assert.deepStrictEqual( base.e, tc.e.map( num ), tc.name + ': E' );
		assert.deepStrictEqual( base.A, expected, tc.name + ': A' );
		other = runBattery( tc, strided, tc.name + ': strided' );
		assert.deepStrictEqual( other, base, tc.name + ': strided layout agrees' );
		other = runBattery( tc, rowMajor, tc.name + ': row-major' );
		assert.deepStrictEqual( other, base, tc.name + ': row-major layout agrees' );
	}
});

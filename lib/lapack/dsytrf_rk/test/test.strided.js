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
import dsytrfrk from './../lib/strided.js';
import battery from './fixtures/battery.json' with { type: 'json' };
import dsytrs3 from './../../dsytrs_3/lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'dsytrf_rk.jsonl' ), 'utf8' ).trim().split( '\n' ); // eslint-disable-line max-len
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
	for ( i = 0; i < FIXTURES.length; i++ ) {
		if ( FIXTURES[ i ].name === name ) {
			return FIXTURES[ i ];
		}
	}
	return null;
}

/**
* Asserts two scalars are approximately equal (mixed relative/absolute).
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts two arrays are element-wise approximately equal.
*
* @private
* @param {ArrayLikeObject} actual - actual array
* @param {ArrayLikeObject} expected - expected array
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
* Converts Fortran 1-based IPIV to 0-based JS IPIV. Negative entries (2x2 pivots) keep their bitwise-NOT-encoded numeric value.
*
* @private
* @param {ArrayLikeObject} fipiv - Fortran IPIV array
* @returns {Array} 0-based JS IPIV array
*/
function convertIPIV( fipiv ) {
	const out = [];
	let i;
	for ( i = 0; i < fipiv.length; i++ ) {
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
	for ( i = 0; i < arr.length; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}

/**
* Builds the 50x50 Fortran fixture input: lower triangle filled with sin/cos, diagonal boosted.
*
* @private
* @returns {Float64Array} input matrix (column-major, lower triangle)
*/
function build50Lower() {
	const A = new Float64Array( 50 * 50 );
	let i, j;
	for ( j = 1; j <= 50; j++ ) {
		for ( i = j; i <= 50; i++ ) {
			A[ ( ( j - 1 ) * 50 ) + ( i - 1 ) ] = ( Math.sin( i * 0.7 ) * Math.cos( j * 0.3 ) ) + ( 0.5 * Math.sin( ( i + j ) * 0.13 ) ); // eslint-disable-line max-len
		}
		A[ ( ( j - 1 ) * 50 ) + ( j - 1 ) ] = 50.0 + ( j * 0.1 );
	}
	return A;
}

/**
* Builds the 50x50 Fortran fixture input: upper triangle filled with sin/cos, diagonal boosted.
*
* @private
* @returns {Float64Array} input matrix (column-major, upper triangle)
*/
function build50Upper() {
	const A = new Float64Array( 50 * 50 );
	let i, j;
	for ( j = 1; j <= 50; j++ ) {
		for ( i = 1; i <= j; i++ ) {
			A[ ( ( j - 1 ) * 50 ) + ( i - 1 ) ] = ( Math.sin( i * 0.7 ) * Math.cos( j * 0.3 ) ) + ( 0.5 * Math.sin( ( i + j ) * 0.13 ) ); // eslint-disable-line max-len
		}
		A[ ( ( j - 1 ) * 50 ) + ( j - 1 ) ] = 50.0 + ( j * 0.1 );
	}
	return A;
}

/**
* Builds the 33x33 Fortran fixture input: lower triangle filled with sin/cos, diagonal boosted.
*
* @private
* @returns {Float64Array} input matrix (column-major, lower triangle)
*/
function build33Lower() {
	const A = new Float64Array( 33 * 33 );
	let i, j;
	for ( j = 1; j <= 33; j++ ) {
		for ( i = j; i <= 33; i++ ) {
			A[ ( ( j - 1 ) * 33 ) + ( i - 1 ) ] = ( Math.sin( i * 1.1 ) * Math.cos( j * 0.5 ) ) + ( 0.3 * Math.sin( i * j * 0.07 ) ); // eslint-disable-line max-len
		}
		A[ ( ( j - 1 ) * 33 ) + ( j - 1 ) ] = 33.0 + ( j * 0.05 );
	}
	return A;
}

/**
* Builds the 33x33 Fortran fixture input: upper triangle filled with sin/cos, diagonal boosted.
*
* @private
* @returns {Float64Array} input matrix (column-major, upper triangle)
*/
function build33Upper() {
	const A = new Float64Array( 33 * 33 );
	let i, j;
	for ( j = 1; j <= 33; j++ ) {
		for ( i = 1; i <= j; i++ ) {
			A[ ( ( j - 1 ) * 33 ) + ( i - 1 ) ] = ( Math.sin( i * 1.1 ) * Math.cos( j * 0.5 ) ) + ( 0.3 * Math.sin( i * j * 0.07 ) ); // eslint-disable-line max-len
		}
		A[ ( ( j - 1 ) * 33 ) + ( j - 1 ) ] = 33.0 + ( j * 0.05 );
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
* @param {Float64Array} A - input matrix (column-major)
* @param {number} tol - element tolerance
*/
function runCase( caseName, uplo, N, A, tol ) {
	const ipiv = new Int32Array( N );
	const e = new Float64Array( N );
	const tc = findCase( caseName );
	const info = dsytrfrk( uplo, N, A, 1, N, 0, e, 1, 0, ipiv, 1, 0, new Float64Array( 2000 ), 1, 0 ); // the fixtures' LWORK, so the block size is the reference's at every N
	assertArrayClose( A, tc.a, tol, caseName + ': a' );
	assertArrayClose( e, tc.e, tol, caseName + ': e' );
	assert.equal( info, tc.info, caseName + ': info' );
	assert.deepEqual( toArray( ipiv ), convertIPIV( tc.ipiv ), caseName + ': ipiv' );
}


// TESTS //

test( 'dsytrf_rk: 4x4_lower', function t() {
	const A = new Float64Array( [ 4, 2, 1, 0, 0, 5, 2, 1, 0, 0, 6, 3, 0, 0, 0, 8 ] ); // eslint-disable-line max-len
	runCase( '4x4_lower', 'lower', 4, A, 1e-13 );
});

test( 'dsytrf_rk: 4x4_upper', function t() {
	const A = new Float64Array( [ 4, 0, 0, 0, 2, 5, 0, 0, 1, 2, 6, 0, 0, 1, 3, 8 ] ); // eslint-disable-line max-len
	runCase( '4x4_upper', 'upper', 4, A, 1e-13 );
});

test( 'dsytrf_rk: 4x4_indef_lower (forces 2x2 pivots)', function t() {
	const A = new Float64Array( [ 0, 1, 2, 3, 0, 0, 4, 5, 0, 0, 0, 6, 0, 0, 0, 0 ] ); // eslint-disable-line max-len
	runCase( '4x4_indef_lower', 'lower', 4, A, 1e-13 );
});

test( 'dsytrf_rk: 4x4_indef_upper (forces 2x2 pivots)', function t() {
	const A = new Float64Array( [ 0, 0, 0, 0, 1, 0, 0, 0, 2, 4, 0, 0, 3, 5, 6, 0 ] ); // eslint-disable-line max-len
	runCase( '4x4_indef_upper', 'upper', 4, A, 1e-13 );
});

test( 'dsytrf_rk: n=0 quick return (via base)', function t() {
	const ipiv = new Int32Array( 0 );
	const e = new Float64Array( 0 );
	const A = new Float64Array( 0 );
	const info = dsytrfrk( 'lower', 0, A, 1, 1, 0, e, 1, 0, ipiv, 1, 0, new Float64Array( 1 ), 1, 0 );
	assert.equal( info, 0, 'info' );
});

test( 'dsytrf_rk: n=1', function t() {
	const A = new Float64Array( [ 7 ] );
	runCase( 'n_one', 'lower', 1, A, 1e-13 );
});

test( 'dsytrf_rk: singular_lower (info > 0)', function t() {
	const A = new Float64Array( [ 0, 0, 0, 0 ] );
	runCase( 'singular_lower', 'lower', 2, A, 1e-13 );
});

test( 'dsytrf_rk: 5x5_lower (1x1 + 2x2 pivots)', function t() {
	const A = new Float64Array( [ 4, 1, -2, 0.5, 1.5, 0, -3, 1, 2, 0, 0, 0, 5, -1, 0.5, 0, 0, 0, 2, 1, 0, 0, 0, 0, -4 ] ); // eslint-disable-line max-len
	runCase( '5x5_lower', 'lower', 5, A, 1e-13 );
});

test( 'dsytrf_rk: 5x5_upper (1x1 + 2x2 pivots)', function t() {
	const A = new Float64Array( [ 4, 0, 0, 0, 0, 1, -3, 0, 0, 0, -2, 1, 5, 0, 0, 0.5, 2, -1, 2, 0, 1.5, 0, 0.5, 1, -4 ] ); // eslint-disable-line max-len
	runCase( '5x5_upper', 'upper', 5, A, 1e-13 );
});

test( 'dsytrf_rk: 50x50_lower_blocked (LWORK = 2000, as in the fixture, shrinks NB to 40: the blocked dlasyf_rk path, as in the reference)', function t() {
	runCase( '50x50_lower_blocked', 'lower', 50, build50Lower(), 1e-11 );
});

test( 'dsytrf_rk: 50x50_upper_blocked (LWORK = 2000, as in the fixture, shrinks NB to 40: the blocked dlasyf_rk path, as in the reference)', function t() {
	runCase( '50x50_upper_blocked', 'upper', 50, build50Upper(), 1e-11 );
});

test( 'dsytrf_rk: 33x33_lower_blocked (N < NB = 64: unblocked, as in the reference)', function t() {
	runCase( '33x33_lower_blocked', 'lower', 33, build33Lower(), 1e-11 );
});

test( 'dsytrf_rk: 33x33_upper_blocked (N < NB = 64: unblocked, as in the reference)', function t() {
	runCase( '33x33_upper_blocked', 'upper', 33, build33Upper(), 1e-11 );
});

test( 'dsytrf_rk: throws RangeError when WORK is null', function t() {
	const N = 33;
	assert.throws( function throws() {
		dsytrfrk( 'lower', N, new Float64Array( N * N ), 1, N, 0, new Float64Array( N ), 1, 0, new Int32Array( N ), 1, 0, null, 1, 0 );
	}, RangeError );
});

test( 'dsytrf_rk: throws RangeError when WORK is too short from its offset (below the minimum of 1)', function t() {
	const N = 33;
	assert.throws( function throws() {
		dsytrfrk( 'upper', N, new Float64Array( N * N ), 1, N, 0, new Float64Array( N ), 1, 0, new Int32Array( N ), 1, 0, new Float64Array( 1 ), 1, 1 );
	}, RangeError );
});

test( 'dsytrf_rk: throws RangeError for non-unit strideWork', function t() {
	const N = 2;
	assert.throws( function throws() {
		dsytrfrk( 'lower', N, new Float64Array( [ 4.0, 1.0, 1.0, 3.0 ] ), 1, N, 0, new Float64Array( N ), 1, 0, new Int32Array( N ), 1, 0, new Float64Array( N ), 2, 0 );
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
* @returns {Float64Array} matrix
*/
function wsMatrix( N ) {
	const A = new Float64Array( N * N );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			A[ i + ( j * N ) ] = Math.sin( ( ( i + 1 ) * ( j + 1 ) ) + i + j );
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
	let xm, am, rm, r, s, i, j;
	rm = 0.0;
	xm = 0.0;
	am = 0.0;
	for ( i = 0; i < N; i++ ) {
		r = -b[ i ];
		s = 0.0;
		for ( j = 0; j < N; j++ ) {
			r += a[ i + ( j * N ) ] * x[ j ];
			s += Math.abs( a[ i + ( j * N ) ] );
		}
		am = Math.max( am, s );
		rm = Math.max( rm, Math.abs( r ) );
		xm = Math.max( xm, Math.abs( x[ i ] ) );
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
	const a = A0;
	const A = new Float64Array( a );
	const b = new Float64Array( N );
	const B = b;
	const e = new Float64Array( N );
	const ipiv = new Int32Array( N );
	let info, b0, W, w, i;
	for ( i = 0; i < N; i++ ) {
		b[ i ] = 1.0 + ( i / N );
	}
	b0 = b.slice();
	W = new Float64Array( lwork );
	w = W;
	for ( i = 0; i < w.length; i++ ) {
		w[ i ] = NaN; // poisoned: a read of unwritten WORK would spoil the solution
	}
	info = dsytrfrk( uplo, N, A, 1, N, 0, e, 1, 0, ipiv, 1, 0, W, 1, 0 );
	assert.equal( info, 0, 'info' );
	dsytrs3( uplo, N, 1, A, 1, N, 0, e, 1, 0, ipiv, 1, 0, B, 1, N, 0 );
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
		assert.ok( opt.residual < 1e-12, uplos[ u ] + ': optimal-WORK residual ' + opt.residual );
		assert.ok( got.residual < 1e-12, uplos[ u ] + ': lwork=' + lwork + ' residual ' + got.residual );
		d = 0.0;
		s = 0.0;
		for ( i = 0; i < N; i++ ) {
			d = Math.max( d, Math.abs( got.x[ i ] - opt.x[ i ] ) );
			s = Math.max( s, Math.abs( opt.x[ i ] ) );
		}
		assert.ok( d / s < 1e-8, uplos[ u ] + ': solution differs from the optimal-WORK one by ' + ( d / s ) );
	}
}

test( 'dsytrf_rk: WORK of the reference minimum (1) past the blocking threshold falls back to the unblocked path (N = 70)', function t() {
	wsCompare( 70, 1 );
});

test( 'dsytrf_rk: an intermediate WORK (N*8) past the blocking threshold shrinks the block size (N = 70)', function t() {
	wsCompare( 70, 70 * 8 );
});

test( 'dsytrf_rk: a WORK just below the optimum (N*64 - 1) shrinks the block size to 63 (N = 70)', function t() {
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
		assert.ok( got.residual < 1e-12, uplos[ u ] + ': residual ' + got.residual );
		for ( i = 0; i < got.work.length; i++ ) {
			assert.ok( Number.isNaN( got.work[ i ] ), uplos[ u ] + ': WORK[ ' + i + ' ] was written' );
		}
	}
}

test( 'dsytrf_rk: between the old block size (32) and the reference NB = ILAENV( 1 ) = 64, the optimal WORK takes the unblocked path, as in the reference, leaving WORK untouched (N = 50)', function t() {
	wsUntouched( 50, 50 * 64 );
});

test( 'dsytrf_rk: a WORK of N*7, below the reference NBMIN = ILAENV( 2 ) = 8, takes the unblocked path, leaving WORK untouched (N = 70)', function t() {
	wsUntouched( 70, 70 * 7 );
});


// REFERENCE BATTERY (ticket 0110) //

// `fixtures/battery.json` holds, for UPLO = 'U' and 'L', N up to 11 with LDA =
// N or more, symmetric matrices from eleven families (diagonally dominant,
// zero diagonal, tiny diagonal, log-spread off-diagonals so the rook search
// loops, one row/column of large entries first, in the middle or last, one
// zero row/column, log-uniform, small integers with exact ties, every entry
// below SFMIN, log-uniform around SFMIN, rank one), plus cases found by
// mutating base.js, with the reference outputs A, E, IPIV and INFO
// (`test/fortran/test_dsytrf_rk.f90`). ILAENV gives NB = 64 and NBMIN = 8, and
// NB shrinks to LWORK / N only when 64 < N, so all of those run the unblocked
// kernel. The blocked cases (several DLASYF_RK panels, then DSYTF2_RK) have N =
// 65 to 70 and LWORK = 8N to 12N; with them N = 64 (unblocked whatever LWORK
// is) and N = 70 with LWORK below 8N (unblocked). Their A is too large for the
// fixture, so it comes from an exact formula that `genSym` repeats bit for bit
// (`fam`, `seed`, `zc`), and the reference A is stored as its UPLO triangle
// (`Ap`). Every case also records WUSED, the number of WORK(2:LWORK) entries
// the call wrote (the reference's WORK(1) is the optimal LWORK, which the JS
// does not report), so the path taken is checked exactly.
// Each case runs twice: column-major with the reference's LDA and WORK of
// exactly LWORK elements (the routine reads its length as LWORK), the unused
// triangle, the rows past N, E, WORK and IPIV poisoned, and a distinct poison
// value in every slot outside the arrays; the outputs must match the reference
// bit for bit and every outside slot must keep its value. Then A with a row
// stride of 2 and a padded column stride, strided E and IPIV, WORK at another
// offset (strided.js takes only a unit WORK stride) and nonzero offsets, which must agree with the first run bit
// for bit; there the unused triangle holds finite poison instead of NaN, so a
// stray write through it shows.
//
// The panels update with DGEMV, whose JS kernel sums in another order than the
// reference's (ticket 0133). With the reference-order variant
// (`bench/dgemv-opt/variants/v0-reference.js`) swapped in for DLASYF_RK's
// DGEMV, every case matches bit for bit. With the JS kernel the blocked cases
// in `REORDERED` differ by up to 45 ulps of the largest |entry| (integer
// matrices whose pivots grow, over several panels): their A and E are compared
// to 64 ulps of the largest |entry| of the reference A and E, while IPIV, INFO
// and WUSED stay exact, as does every other case. The layout run keeps A
// column-oriented (row stride <= column stride) because DGEMV picks its loop
// order from the strides, and a row-major layout sums in yet another order.

const SENTINEL = 4.9896007738368e+291; // 2^969
const TWO_M20 = 9.5367431640625e-7; // 2^-20
const IPIV_POISON = -987654;
const ALPHA = ( 1.0 + Math.sqrt( 17.0 ) ) / 8.0;
const TWO_M530 = Math.pow( 2.0, -530 );
const EPS = 2.220446049250313e-16;
const REORDERED = new Set([
	'battery_73_gen1_U_n65_lw520',
	'battery_74_gen1_L_n65_lw520',
	'battery_75_gen1_L_n65_lw520',
	'battery_76_gen2_U_n66_lw594',
	'battery_77_gen2_L_n66_lw594',
	'battery_78_gen4_U_n67_lw670',
	'battery_79_gen4_L_n67_lw670'
]);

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
* Returns the poison for slot `idx`: a distinct multiple of 2^969, exact for every index used here.
*
* @private
* @param {NonNegativeInteger} idx - slot index
* @returns {number} poison
*/
function sentinel( idx ) {
	return SENTINEL * ( 1.0 + ( idx * TWO_M20 ) );
}

/**
* Asserts that computed entries agree with the reference to 64 ulps of the largest reference entry (ticket 0133).
*
* @private
* @param {Array} actual - computed entries
* @param {Array} expected - reference entries
* @param {number} scale - largest absolute reference entry
* @param {string} msg - message
*/
function assertReorderedClose( actual, expected, scale, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length' );
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Object.is( actual[ i ], expected[ i ] ) || Math.abs( actual[ i ] - expected[ i ] ) <= 64.0 * EPS * scale, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
	}
}

/**
* Returns the largest absolute non-NaN entry of an array.
*
* @private
* @param {Array} x - entries
* @returns {number} largest absolute entry
*/
function maxAbs( x ) {
	let m = 0.0;
	let i;
	for ( i = 0; i < x.length; i++ ) {
		if ( Math.abs( x[ i ] ) > m ) {
			m = Math.abs( x[ i ] );
		}
	}
	return m;
}

/**
* Returns the symmetric N-by-N matrix (column-major) of a formula case, as `run_blocked` in `test/fortran/test_dsytrf_rk.f90` builds it.
*
* @private
* @param {PositiveInteger} fam - family (1: c; 2: c * 2^e; 3: c * 2^-1060; 4: c * ALPHA on the diagonal)
* @param {PositiveInteger} seed - Park-Miller seed
* @param {NonNegativeInteger} zc - 1-based row/column set to zero (0 for none)
* @param {PositiveInteger} N - order
* @returns {Float64Array} matrix
*/
function genSym( fam, seed, zc, N ) {
	const S = new Float64Array( N * N );
	let st = seed;
	let c;
	let v;
	let i;
	let j;
	for ( j = 1; j <= N; j++ ) {
		for ( i = 1; i <= j; i++ ) {
			st = ( st * 16807 ) % 2147483647;
			c = ( st % 7 ) - 3;
			v = c;
			if ( fam === 2 ) {
				st = ( st * 16807 ) % 2147483647;
				v = c * Math.pow( 2.0, ( st % 41 ) - 20 );
			} else if ( fam === 3 ) {
				v = c * TWO_M530 * TWO_M530;
			} else if ( fam === 4 && i === j ) {
				v = c * ALPHA;
			}
			if ( i === zc || j === zc ) {
				v = 0.0;
			}
			S[ ( i - 1 ) + ( ( j - 1 ) * N ) ] = v;
			S[ ( j - 1 ) + ( ( i - 1 ) * N ) ] = v;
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
* Asserts that every slot of `X` not in `used` still holds its poison.
*
* @private
* @param {Float64Array} X - buffer
* @param {Set} used - indices of the array's own slots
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
* Runs one battery case in a given layout and returns its outputs, asserting that every poisoned slot kept its poison.
*
* @private
* @param {Object} tc - test case
* @param {Object} lay - layout (`sA1`, `sA2`, `oA`, `sE`, `oE`, `sP`, `oP`, `sWk`, `oWk`, `pad`, `nanTri`: NaN, rather than finite poison, in the unused triangle)
* @param {string} msg - message
* @returns {Object} outputs (`A` as N*N column-major, `e`, `ipiv`, `info`, `wused`)
*/
function runBattery( tc, lay, msg ) {
	const N = tc.N;
	const S = ( tc.A0 ) ? null : genSym( tc.fam, tc.seed, tc.zc, N );
	const A = new Float64Array( lay.oA + ( lay.sA1 * N ) + ( lay.sA2 * N ) + lay.pad );
	const E = new Float64Array( lay.oE + ( lay.sE * N ) + lay.pad );
	const P = new Int32Array( lay.oP + ( lay.sP * N ) + lay.pad );
	const WORK = new Float64Array( lay.oWk + ( lay.sWk * tc.lwork ) ); // LWORK = floor( ( length - offset ) / stride )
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
	for ( idx = 0; idx < A.length; idx++ ) {
		A[ idx ] = sentinel( idx );
	}
	for ( idx = 0; idx < E.length; idx++ ) {
		E[ idx ] = sentinel( idx );
	}
	for ( idx = 0; idx < WORK.length; idx++ ) {
		WORK[ idx ] = sentinel( idx );
	}
	for ( i = 0; i < tc.lwork; i++ ) {
		idx = lay.oWk + ( i * lay.sWk );
		inW.add( idx );
		WORK[ idx ] = NaN;
	}
	P.fill( IPIV_POISON - 1 );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = lay.oA + ( i * lay.sA1 ) + ( j * lay.sA2 );
			inA.add( idx );
			if ( inTri( tc.uplo, i, j ) ) {
				A[ idx ] = ( S ) ? S[ i + ( j * N ) ] : num( tc.A0[ i + ( j * tc.lda ) ] );
			} else {
				A[ idx ] = ( lay.nanTri ) ? NaN : -sentinel( idx );
			}
		}
		idx = lay.oE + ( j * lay.sE );
		inE.add( idx );
		E[ idx ] = NaN;
		P[ lay.oP + ( j * lay.sP ) ] = IPIV_POISON;
	}
	out.info = dsytrfrk( ( tc.uplo === 'U' ) ? 'upper' : 'lower', N, A, lay.sA1, lay.sA2, lay.oA, E, lay.sE, lay.oE, P, lay.sP, lay.oP, WORK, lay.sWk, lay.oWk ); // eslint-disable-line max-len
	assertOutside( A, inA, msg + ': A' );
	assertOutside( E, inE, msg + ': E' );
	assertOutside( WORK, inW, msg + ': WORK' );
	out.wused = 0;
	for ( i = 1; i < tc.lwork; i++ ) {
		if ( !Number.isNaN( WORK[ lay.oWk + ( i * lay.sWk ) ] ) ) {
			out.wused += 1;
		}
	}
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = lay.oA + ( i * lay.sA1 ) + ( j * lay.sA2 );
			if ( inTri( tc.uplo, i, j ) || lay.nanTri ) {
				out.A.push( A[ idx ] );
			} else {
				assert.ok( A[ idx ] === -sentinel( idx ), msg + ': unused triangle slot ' + idx + ' was written' );
				out.A.push( NaN );
			}
		}
		out.e.push( E[ lay.oE + ( j * lay.sE ) ] );
		out.ipiv.push( P[ lay.oP + ( j * lay.sP ) ] );
	}
	for ( idx = 0; idx < P.length; idx++ ) {
		if ( idx < lay.oP || ( idx - lay.oP ) % lay.sP !== 0 || ( idx - lay.oP ) / lay.sP >= N ) {
			assert.equal( P[ idx ], IPIV_POISON - 1, msg + ': slot ' + idx + ' outside IPIV was written' );
		}
	}
	return out;
}

test( 'dsytrf_rk.strided: reference battery (A, E, IPIV, INFO; blocked and unblocked; poisoned storage; sentinels; layout invariance)', function t() {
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
	let expectedE;
	let expected;
	let other;
	let scale;
	let base;
	let tc;
	let p;
	let i;
	let j;
	let k;
	assert.ok( battery.length > 0, 'battery is not empty' );
	for ( k = 0; k < battery.length; k++ ) {
		tc = battery[ k ];
		unit.sA2 = tc.lda;
		strided.sA2 = ( 2 * tc.N ) + 5;
		base = runBattery( tc, unit, tc.name );
		expected = [];
		p = 0;
		for ( j = 0; j < tc.N; j++ ) {
			for ( i = 0; i < tc.N; i++ ) {
				if ( !inTri( tc.uplo, i, j ) ) {
					expected.push( NaN );
				} else if ( tc.Ap ) {
					expected.push( num( tc.Ap[ p ] ) );
					p += 1;
				} else {
					expected.push( num( tc.A[ i + ( j * tc.lda ) ] ) );
				}
			}
		}
		assert.equal( base.info, tc.info, tc.name + ': info' );
		assert.equal( base.wused, tc.wused, tc.name + ': WORK entries written' );
		assert.deepStrictEqual( base.ipiv, convertIPIV( tc.ipiv ), tc.name + ': IPIV' );
		expectedE = tc.e.map( num );
		if ( REORDERED.has( tc.name ) ) {
			scale = Math.max( maxAbs( expected ), maxAbs( expectedE ) );
			assertReorderedClose( base.e, expectedE, scale, tc.name + ': E' );
			assertReorderedClose( base.A, expected, scale, tc.name + ': A' );
		} else {
			assert.deepStrictEqual( base.e, expectedE, tc.name + ': E' );
			assert.deepStrictEqual( base.A, expected, tc.name + ': A' );
		}
		other = runBattery( tc, strided, tc.name + ': strided' );
		assert.deepStrictEqual( other, base, tc.name + ': strided layout agrees' );
	}
});

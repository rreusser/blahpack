/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, camelcase, max-len, max-lines, max-lines-per-function, max-statements */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgetrf from './../../zgetrf/lib/base.js';
import zgetrs from './../../zgetrs/lib/base.js';
import zla_gerfsx_extended from './../lib/strided.js';


// VARIABLES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'zla_gerfsx_extended.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( parse );

// Matrix A used in the notrans and conjtrans cases (column-major):
const A_NOTRANS_DATA = [
	4.0,
	1.0,
	1.0,
	0.0,
	0.5,
	0.2,
	1.0,
	-0.5,
	3.0,
	0.5,
	0.2,
	0.1,
	0.3,
	0.1,
	0.4,
	-0.2,
	2.5,
	0.3
];
const B_NOTRANS_DATA = [
	1.0,
	0.5,
	2.0,
	-0.5,
	0.5,
	1.0
];


// FUNCTIONS //

/**
* Parses a single JSONL line.
*
* @private
* @param {string} line - JSONL line
* @returns {Object} parsed fixture
*/
function parse( line ) {
	return JSON.parse( line );
}

/**
* Finds a test fixture by name.
*
* @private
* @param {string} name - fixture case name
* @returns {Object} matching fixture object
*/
function findCase( name ) {
	let i;
	for ( i = 0; i < fixture.length; i++ ) {
		if ( fixture[ i ].name === name ) {
			return fixture[ i ];
		}
	}
	return null;
}

/**
* Asserts that two scalar values are close.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} atol - absolute tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, atol, msg ) {
	const scale = ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	const diff = Math.abs( actual - expected );
	assert.ok( diff <= atol * scale, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts that two arrays are elementwise close.
*
* @private
* @param {ArrayLikeObject} actual - actual values
* @param {ArrayLikeObject} expected - expected values
* @param {number} atol - absolute tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, atol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], atol, msg + '[' + i + ']' );
	}
}

/**
* Reinterprets a Complex128Array as a plain Array for comparison.
*
* @private
* @param {Complex128Array} z - complex array
* @returns {Array} plain array of interleaved `[re, im]` pairs
*/
function toArr( z ) {
	const out = [];
	const v = reinterpret( z, 0 );
	let i;
	for ( i = 0; i < v.length; i++ ) {
		out.push( v[ i ] );
	}
	return out;
}

/**
* Factorizes `A` and computes the initial solution `Y = op(A)^{-1} * B`.
*
* @private
* @param {NonNegativeInteger} N - matrix order
* @param {Complex128Array} A - coefficient matrix
* @param {Complex128Array} B - right-hand side
* @param {string} trans - transpose option
* @returns {Object} object containing `AF`, `IPIV`, and `Y`
*/
function factorAndSolve( N, A, B, trans ) {
	let i;

	const IPIV = new Int32Array( N );
	const AF = new Complex128Array( N * N );
	const Y = new Complex128Array( N );
	const afv = reinterpret( AF, 0 );
	const av = reinterpret( A, 0 );
	const bv = reinterpret( B, 0 );
	const yv = reinterpret( Y, 0 );
	for ( i = 0; i < 2 * N * N; i++ ) {
		afv[ i ] = av[ i ];
	}
	for ( i = 0; i < 2 * N; i++ ) {
		yv[ i ] = bv[ i ];
	}
	zgetrf( N, N, AF, 1, N, 0, IPIV, 1, 0 );
	zgetrs( trans, N, 1, AF, 1, N, 0, IPIV, 1, 0, Y, 1, N, 0 );
	return {
		'AF': AF,
		'IPIV': IPIV,
		'Y': Y
	};
}

/**
* Runs `zla_gerfsx_extended` for a single-RHS 3x3 case with the shared A matrix.
*
* @private
* @param {string} trans - transpose option
* @param {boolean} colequ - whether to use column equilibration
* @param {integer} n_norms - number of error bounds
* @param {number} rcond - reciprocal condition estimate
* @param {integer} ithresh - maximum refinement iterations
* @param {boolean} ignore_cwise - whether to ignore componentwise
* @param {Complex128Array} [Ypre] - optional pre-initialized Y (defaults to solve result)
* @returns {Object} object with `Y`, `BERR_OUT`, `ERRS_N`, `ERRS_C`, and `info`
*/
function runCase( trans, colequ, n_norms, rcond, ithresh, ignore_cwise, Ypre ) {

	const A = new Complex128Array( A_NOTRANS_DATA );
	const B = new Complex128Array( B_NOTRANS_DATA );
	const fs = factorAndSolve( 3, A, B, trans );
	const C = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	const BERR_OUT = new Float64Array( 1 );
	const ERRS_N = new Float64Array( 3 );
	const ERRS_C = new Float64Array( 3 );
	const RES = new Complex128Array( 3 );
	const AYB = new Float64Array( 3 );
	const DY = new Complex128Array( 3 );
	const Y_TAIL = new Complex128Array( 3 );
	const Y = Ypre || fs.Y;
	const info = zla_gerfsx_extended( 2, trans, 3, 1, A, 1, 3, 0, fs.AF, 1, 3, 0, fs.IPIV, 1, 0, colequ, C, 1, 0, B, 1, 3, 0, Y, 1, 3, 0, BERR_OUT, 1, 0, n_norms, ERRS_N, 1, 1, 0, ERRS_C, 1, 1, 0, RES, 1, 0, AYB, 1, 0, DY, 1, 0, Y_TAIL, 1, 0, rcond, ithresh, 0.5, 0.25, ignore_cwise );
	return {
		'Y': Y,
		'BERR_OUT': BERR_OUT,
		'ERRS_N': ERRS_N,
		'ERRS_C': ERRS_C,
		'info': info
	};
}


// FUNCTIONS (ERROR BOUNDS) //

const EPS = 2.220446049250313e-16; // double-precision machine epsilon

/**
* Asserts that an error-bound estimate agrees with the reference within a factor of 2.
*
* Error bounds and backward errors measure rounding error, so they inherit the
* summation-order differences of the JS kernels (ticket 0133) and are not
* bit-exact; a relative tolerance is too strict and max(|expected|, 1) checked
* nothing (ticket 0145). A factor of 2 still fails a wrong formula or scaling.
* A bound below eps is compared only as staying below eps.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {string} msg - assertion message
*/
function assertBoundClose( actual, expected, msg ) {
	// Below eps a bound measures a residual at rounding level, and its value is
	// noise: only its staying below eps carries meaning (ticket 0145).
	if ( Math.abs( expected ) < EPS ) {
		assert.ok( Math.abs( actual ) < EPS, msg + ': expected below eps (' + expected + '), got ' + actual );
		return;
	}
	assert.ok( actual / expected >= 0.5 && actual / expected <= 2.0, msg + ': expected ' + expected + ', got ' + actual ); // eslint-disable-line max-len
}

/**
* Asserts that each entry of an array of error-bound estimates agrees with the reference within a factor of 2 (tickets 0133, 0145).
*
* @private
* @param {ArrayLikeObject} actual - actual values
* @param {ArrayLikeObject} expected - expected values
* @param {string} msg - assertion message
*/
function assertBoundArrayClose( actual, expected, msg ) {
	var i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertBoundClose( actual[ i ], expected[ i ], msg + '[' + i + ']' );
	}
}


// TESTS //

test( 'zla_gerfsx_extended: exports a function', function t() {
	assert.equal( typeof zla_gerfsx_extended, 'function' );
});

test( 'zla_gerfsx_extended: notrans_basic', function t() {
	const tc = findCase( 'notrans_basic' );
	const r = runCase( 'no-transpose', true, 2, 1e-3, 10, false, null );
	assert.equal( r.info, 0 );
	assertArrayClose( toArr( r.Y ), tc.Y, 1e-13, 'Y' );
	assertBoundArrayClose( r.BERR_OUT, tc.BERR_OUT, 'BERR_OUT' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertBoundArrayClose( r.ERRS_N, tc.ERRS_N, 'ERRS_N' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertBoundArrayClose( r.ERRS_C, tc.ERRS_C, 'ERRS_C' ); // error bound: factor of 2 (tickets 0133, 0145)
});

test( 'zla_gerfsx_extended: conjtrans_basic', function t() {
	const tc = findCase( 'conjtrans_basic' );
	const r = runCase( 'conjugate-transpose', false, 2, 1e-3, 10, false, null );
	assert.equal( r.info, 0 );
	assertArrayClose( toArr( r.Y ), tc.Y, 1e-13, 'Y' );
	assertBoundArrayClose( r.BERR_OUT, tc.BERR_OUT, 'BERR_OUT' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertBoundArrayClose( r.ERRS_N, tc.ERRS_N, 'ERRS_N' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertBoundArrayClose( r.ERRS_C, tc.ERRS_C, 'ERRS_C' ); // error bound: factor of 2 (tickets 0133, 0145)
});

test( 'zla_gerfsx_extended: no_equ (2x2, N_NORMS=1)', function t() {

	const A = new Complex128Array([
		2.0,
		0.5,
		0.5,
		0.1,
		0.3,
		-0.1,
		3.0,
		0.2
	]);
	const B = new Complex128Array([
		1.0,
		0.0,
		0.5,
		1.0
	]);
	const tc = findCase( 'no_equ' );
	const fs = factorAndSolve( 2, A, B, 'no-transpose' );
	const C = new Float64Array( [ 1.0, 1.0 ] );
	const BERR_OUT = new Float64Array( 1 );
	const ERRS_N = new Float64Array( 3 );
	const ERRS_C = new Float64Array( 3 );
	const RES = new Complex128Array( 2 );
	const AYB = new Float64Array( 2 );
	const DY = new Complex128Array( 2 );
	const Y_TAIL = new Complex128Array( 2 );
	const info = zla_gerfsx_extended( 2, 'no-transpose', 2, 1, A, 1, 2, 0, fs.AF, 1, 2, 0, fs.IPIV, 1, 0, false, C, 1, 0, B, 1, 2, 0, fs.Y, 1, 2, 0, BERR_OUT, 1, 0, 1, ERRS_N, 1, 1, 0, ERRS_C, 1, 1, 0, RES, 1, 0, AYB, 1, 0, DY, 1, 0, Y_TAIL, 1, 0, 1e-2, 10, 0.5, 0.25, false );
	assert.equal( info, 0 );
	assertArrayClose( toArr( fs.Y ), tc.Y, 1e-13, 'Y' );
	assertBoundArrayClose( BERR_OUT, tc.BERR_OUT, 'BERR_OUT' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertBoundArrayClose( ERRS_N, tc.ERRS_N, 'ERRS_N' ); // error bound: factor of 2 (tickets 0133, 0145)

	// N_NORMS = 1 → ERRS_C is never written; slot 2 should remain zero.
	assert.equal( ERRS_C[ 1 ], 0.0, 'ERRS_C slot 2 untouched' );
});

test( 'zla_gerfsx_extended: n_zero (quick return)', function t() {
	const BERR_OUT = new Float64Array( [ 42.0 ] );
	const ERRS_N = new Float64Array( [ 99.0, 99.0, 99.0 ] );
	const ERRS_C = new Float64Array( [ 88.0, 88.0, 88.0 ] );
	const info = zla_gerfsx_extended( 2, 'no-transpose', 0, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Int32Array( 1 ), 1, 0, false, new Float64Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, BERR_OUT, 1, 0, 2, ERRS_N, 1, 1, 0, ERRS_C, 1, 1, 0, new Complex128Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 0, new Complex128Array( 1 ), 1, 0, 1e-3, 10, 0.5, 0.25, false );
	assert.equal( info, 0 );
	assert.equal( BERR_OUT[ 0 ], 42.0 );
	assert.equal( ERRS_N[ 0 ], 99.0 );
	assert.equal( ERRS_C[ 0 ], 88.0 );
});

test( 'zla_gerfsx_extended: ignore_cwise', function t() {
	const tc = findCase( 'ignore_cwise' );
	const r = runCase( 'no-transpose', true, 1, 1e-3, 10, true, null );
	assert.equal( r.info, 0 );
	assertArrayClose( toArr( r.Y ), tc.Y, 1e-13, 'Y' );
	assertBoundArrayClose( r.BERR_OUT, tc.BERR_OUT, 'BERR_OUT' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertBoundArrayClose( r.ERRS_N, tc.ERRS_N, 'ERRS_N' ); // error bound: factor of 2 (tickets 0133, 0145)
});

test( 'zla_gerfsx_extended: rcond=0 triggers precision promotion', function t() {
	const r = runCase( 'no-transpose', true, 2, 0.0, 10, false, null );
	assert.equal( r.info, 0 );
});

test( 'zla_gerfsx_extended: ithresh=1 single-iteration', function t() {
	const r = runCase( 'no-transpose', true, 2, 1e-3, 1, false, null );
	assert.equal( r.info, 0 );
});

test( 'zla_gerfsx_extended: yk=0 with nonzero dyk', function t() {

	const A = new Complex128Array( A_NOTRANS_DATA );
	const B = new Complex128Array( B_NOTRANS_DATA );
	const fs = factorAndSolve( 3, A, B, 'no-transpose' );
	const fv = reinterpret( fs.Y, 0 );
	fv[ 0 ] = 0.0;
	fv[ 1 ] = 0.0;
	const r = runCase( 'no-transpose', true, 2, 1e-3, 10, false, fs.Y );
	assert.equal( r.info, 0 );
});

test( 'zla_gerfsx_extended: transpose trans_type', function t() {
	const r = runCase( 'transpose', true, 2, 1e-3, 10, false, null );
	assert.equal( r.info, 0 );
});

test( 'zla_gerfsx_extended: rcond=0 ithresh=100 forces EXTRA_Y path', function t() {
	// rcond=0 makes `incr_prec` always set, driving y_prec_state to EXTRA_Y
	// Quickly so subsequent iterations exercise the `zla_wwaddw` update
	// Path and the `x_state === EXTRA_Y` transition branches.
	const r = runCase( 'no-transpose', true, 2, 0.0, 100, false, null );
	assert.equal( r.info, 0 );
});

test( 'zla_gerfsx_extended: large rthresh forces NOPROG state', function t() {

	// Very large rthresh (well above 1.0) prevents progress being detected, so the dxrat > rthresh branch is effectively never taken and we stay in WORKING. Together with a very small dz_ub, this forces the Z_STATE unstable/working oscillation branches.
	const BERR_OUT = new Float64Array( 1 );
	const ERRS_C = new Float64Array( 3 );
	const ERRS_N = new Float64Array( 3 );
	const Y_TAIL = new Complex128Array( 3 );
	const AYB = new Float64Array( 3 );
	const DY = new Complex128Array( 3 );
	const RES = new Complex128Array( 3 );
	const C = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	const A = new Complex128Array( A_NOTRANS_DATA );
	const B = new Complex128Array( B_NOTRANS_DATA );
	const fs = factorAndSolve( 3, A, B, 'no-transpose' );
	const info = zla_gerfsx_extended( 2, 'no-transpose', 3, 1, A, 1, 3, 0, fs.AF, 1, 3, 0, fs.IPIV, 1, 0, false, C, 1, 0, B, 1, 3, 0, fs.Y, 1, 3, 0, BERR_OUT, 1, 0, 2, ERRS_N, 1, 1, 0, ERRS_C, 1, 1, 0, RES, 1, 0, AYB, 1, 0, DY, 1, 0, Y_TAIL, 1, 0, 0.0, 100, 2.0, 1e-18, false );
	assert.equal( info, 0 );
});

test( 'zla_gerfsx_extended: zero Y triggers HUGEVAL dx_x branch', function t() {
	let i;

	// Force Y := 0 so that yk = 0 for all i and dyk > 0, causing `dz_z = HUGEVAL` and `normx = 0` to hit the `normdx !== 0` branch.
	const BERR_OUT = new Float64Array( 1 );
	const ERRS_C = new Float64Array( 3 );
	const ERRS_N = new Float64Array( 3 );
	const Y_TAIL = new Complex128Array( 3 );
	const AYB = new Float64Array( 3 );
	const DY = new Complex128Array( 3 );
	const RES = new Complex128Array( 3 );
	const C = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	const A = new Complex128Array( A_NOTRANS_DATA );
	const B = new Complex128Array( B_NOTRANS_DATA );
	const fs = factorAndSolve( 3, A, B, 'no-transpose' );
	const yv = reinterpret( fs.Y, 0 );
	for ( i = 0; i < 6; i++ ) {
		yv[ i ] = 0.0;
	}
	const info = zla_gerfsx_extended( 2, 'no-transpose', 3, 1, A, 1, 3, 0, fs.AF, 1, 3, 0, fs.IPIV, 1, 0, false, C, 1, 0, B, 1, 3, 0, fs.Y, 1, 3, 0, BERR_OUT, 1, 0, 2, ERRS_N, 1, 1, 0, ERRS_C, 1, 1, 0, RES, 1, 0, AYB, 1, 0, DY, 1, 0, Y_TAIL, 1, 0, 1e-3, 10, 0.5, 0.25, false );
	assert.equal( info, 0 );
});

test( 'zla_gerfsx_extended: nrhs=2 multi-rhs', function t() {
	let i;

	const BERR_OUT = new Float64Array( 2 );
	const ERRS_C = new Float64Array( 2 * 3 );
	const ERRS_N = new Float64Array( 2 * 3 );
	const Y_TAIL = new Complex128Array( 3 );
	const tc = findCase( 'notrans_basic' );
	const A = new Complex128Array( A_NOTRANS_DATA );
	const B = new Complex128Array([
		1.0,
		0.5,
		2.0,
		-0.5,
		0.5,
		1.0,
		1.0,
		0.5,
		2.0,
		-0.5,
		0.5,
		1.0
	]);
	const fs1 = factorAndSolve( 3, A, new Complex128Array( B_NOTRANS_DATA ), 'no-transpose' );
	const Y = new Complex128Array( 6 );
	const yv = reinterpret( Y, 0 );
	const fv = reinterpret( fs1.Y, 0 );
	const AYB = new Float64Array( 3 );
	const DY = new Complex128Array( 3 );
	const RES = new Complex128Array( 3 );
	const C = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	for ( i = 0; i < 6; i++ ) {
		yv[ i ] = fv[ i ];
		yv[ 6 + i ] = fv[ i ];
	}
	const info = zla_gerfsx_extended( 2, 'no-transpose', 3, 2, A, 1, 3, 0, fs1.AF, 1, 3, 0, fs1.IPIV, 1, 0, true, C, 1, 0, B, 1, 3, 0, Y, 1, 3, 0, BERR_OUT, 1, 0, 2, ERRS_N, 1, 2, 0, ERRS_C, 1, 2, 0, RES, 1, 0, AYB, 1, 0, DY, 1, 0, Y_TAIL, 1, 0, 1e-3, 10, 0.5, 0.25, false );
	assert.equal( info, 0 );
	assertBoundClose( BERR_OUT[ 0 ], tc.BERR_OUT[ 0 ], 'BERR_OUT[0]' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertBoundClose( BERR_OUT[ 1 ], tc.BERR_OUT[ 0 ], 'BERR_OUT[1]' ); // error bound: factor of 2 (tickets 0133, 0145)
});

test( 'zla_gerfsx_extended: normwise bound is frozen when x converges before the componentwise loop stops', function t() {
	// A = I, b = [1, 1e-17], initial y = [1, 0.9e-17]. Iteration 1: dy = b - y, so dx_x = |dy_2| <= eps (x converges, final_dx_x = dx_x) while dz_z = |dy_2|/|y_2| ~ 0.11 keeps the componentwise state working. Iteration 2: dy ~ 0, z converges and the loop exits. The reported normwise bound must be the dx_x of iteration 1, not the (smaller) dx_x of the last iteration:
	const A = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] );
	const AF = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] );
	const IPIV = new Int32Array( 2 );
	zgetrf( 2, 2, AF, 1, 2, 0, IPIV, 1, 0 );
	const B = new Complex128Array( [ 1.0, 0.0, 1e-17, 0.0 ] );
	const Y = new Complex128Array( [ 1.0, 0.0, 0.9e-17, 0.0 ] );
	const expected = 1e-17 - 0.9e-17;
	const ERRS_N = new Float64Array( 3 );
	const ERRS_C = new Float64Array( 3 );
	const info = zla_gerfsx_extended( 2, 'no-transpose', 2, 1, A, 1, 2, 0, AF, 1, 2, 0, IPIV, 1, 0, false, new Float64Array( 2 ), 1, 0, B, 1, 2, 0, Y, 1, 2, 0, new Float64Array( 1 ), 1, 0, 2, ERRS_N, 1, 1, 0, ERRS_C, 1, 1, 0, new Complex128Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Complex128Array( 2 ), 1, 0, new Complex128Array( 2 ), 1, 0, 1.0, 10, 0.5, 0.25, false );
	assert.equal( info, 0 );
	assert.equal( reinterpret( Y, 0 )[ 2 ], 1e-17 );
	assert.equal( ERRS_N[ 1 ], expected );
	assert.equal( ERRS_C[ 1 ], 0.0 );
});

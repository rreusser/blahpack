/* eslint-disable no-restricted-syntax, max-len, max-lines, max-statements, camelcase */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { format, reinterpret } from '../../../util.js';
import zpotrf from './../../zpotrf/lib/base.js';
import zpotrs from './../../zpotrs/lib/base.js';
import base from './../lib/strided.js';


// VARIABLES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const fixtureLines = readFileSync( path.join( fixtureDir, 'zla_porfsx_extended.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = fixtureLines.map( parseLine );

// Standard refinement parameters matching the Fortran test.
const PREC_TYPE = 1;
const ITHRESH = 10;
const RTHRESH = 0.5;
const DZ_UB = 0.25;
const RCOND = 1.0;
const TOL = 1e-13;

// Shared constant HPD 3x3 matrix (column-major interleaved Float64 layout).
const HPD_3X3 = [
	4.0,
	0.0,
	1.0,
	-1.0,
	0.0,
	0.0,
	1.0,
	1.0,
	3.0,
	0.0,
	1.0,
	0.0,
	0.0,
	0.0,
	1.0,
	0.0,
	2.0,
	0.0
];

// Canonical unit RHS `B = [1, 1, 1]`.
const UNIT_RHS_3 = [
	1.0,
	0.0,
	1.0,
	0.0,
	1.0,
	0.0
];


// FUNCTIONS //

/**
* Parse a single JSONL fixture line.
*
* @private
* @param {string} line - JSONL fixture line
* @throws {Error} when the JSON is malformed
* @returns {Object} fixture case
*/
function parseLine( line ) {
	return JSON.parse( line );
}

/**
* Find a fixture case by name.
*
* @private
* @param {string} name - case name
* @throws {Error} when the named case is not present
* @returns {Object} fixture case
*/
function findCase( name ) {
	let i;
	for ( i = 0; i < fixture.length; i++ ) {
		if ( fixture[ i ].name === name ) {
			return fixture[ i ];
		}
	}
	throw new Error( format( 'fixture case not found: %s', name ) );
}

/**
* Assert two numbers are close.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - diagnostic label
*/
function assertClose( actual, expected, tol, msg ) {
	const denom = ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	const relErr = Math.abs( actual - expected ) / denom;
	assert.ok( relErr <= tol, format( '%s: expected %s, got %s', msg, expected, actual ) );
}

/**
* Assert two arrays are element-wise close.
*
* @private
* @param {Array} actual - actual array
* @param {Array} expected - expected array
* @param {number} tol - tolerance
* @param {string} msg - diagnostic label
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, format( '%s: length mismatch', msg ) );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, format( '%s[%d]', msg, i ) );
	}
}

/**
* Run the refinement driver on an HPD system, constructing AF and initial Y.
*
* @private
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - matrix order
* @param {NonNegativeInteger} nrhs - number of right-hand sides
* @param {Complex128Array} A - input matrix
* @param {Complex128Array} B - right-hand sides
* @param {Object} opts - optional knobs
* @throws {Error} when the Cholesky factor or solve fails
* @returns {Object} `{ info, y, berr_out, err_bnds_norm, err_bnds_comp }`
*/
function runCase( uplo, N, nrhs, A, B, opts ) {
	let info, i, j;

	const opts1 = opts || {};
	const nrhs1 = Math.max( nrhs, 1 );
	const cArr = new Float64Array( Math.max( N, 1 ) );
	const cVal = ( opts1.c === void 0 ) ? 1.0 : opts1.c;
	for ( i = 0; i < cArr.length; i++ ) {
		cArr[ i ] = cVal;
	}
	const AF = new Complex128Array( reinterpret( A, 0 ) );
	if ( N > 0 ) {
		info = zpotrf( uplo, N, AF, 1, N, 0 );
		if ( info !== 0 ) {
			throw new Error( format( 'zpotrf failed: info=%d', info ) );
		}
	}
	const Y = new Complex128Array( reinterpret( B, 0 ) );
	if ( N > 0 && nrhs > 0 ) {
		info = zpotrs( uplo, N, nrhs, AF, 1, N, 0, Y, 1, N, 0 );
		if ( info !== 0 ) {
			throw new Error( format( 'zpotrs failed: info=%d', info ) );
		}
	}
	const RES = new Complex128Array( Math.max( N, 1 ) );
	const DY = new Complex128Array( Math.max( N, 1 ) );
	const Y_TAIL = new Complex128Array( Math.max( N, 1 ) );
	const AYB = new Float64Array( Math.max( N, 1 ) );
	const berr_out = new Float64Array( nrhs1 );
	const err_bnds_norm = new Float64Array( Math.max( nrhs * 3, 1 ) );
	const err_bnds_comp = new Float64Array( Math.max( nrhs * 3, 1 ) );
	for ( j = 0; j < err_bnds_norm.length; j++ ) {
		err_bnds_norm[ j ] = 0.0;
		err_bnds_comp[ j ] = 0.0;
	}
	info = base( PREC_TYPE, uplo, N, nrhs, A, 1, N, 0, AF, 1, N, 0, opts1.colequ === true, cArr, 1, 0, B, 1, N, 0, Y, 1, N, 0, berr_out, 1, 0, ( opts1.n_norms === void 0 ) ? 2 : opts1.n_norms, err_bnds_norm, 1, nrhs1, 0, err_bnds_comp, 1, nrhs1, 0, RES, 1, 0, AYB, 1, 0, DY, 1, 0, Y_TAIL, 1, 0, RCOND, ITHRESH, RTHRESH, DZ_UB, opts1.ignore_cwise === true );
	return {
		'info': info,
		'y': reinterpret( Y, 0 ),
		'berr_out': berr_out,
		'err_bnds_norm': err_bnds_norm,
		'err_bnds_comp': err_bnds_comp
	};
}

/**
* Convert a typed array (or array-like) into a plain `Array`.
*
* @private
* @param {(Array|Float64Array)} arr - input array-like
* @returns {Array} plain `Array` copy
*/
function toArray( arr ) {
	let i;
	const out = [];
	for ( i = 0; i < arr.length; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}

/**
* Verify `out` against the named fixture case with full error-bound checks.
*
* @private
* @param {Object} out - output from `runCase`
* @param {string} name - fixture case name
*/
function checkFull( out, name ) {
	const tc = findCase( name );
	assert.equal( out.info, tc.info, 'info' );
	assertArrayClose( toArray( out.y ), tc.y, TOL, 'y' );
	assertBoundArrayClose( toArray( out.berr_out ), tc.berr_out, 'berr_out' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertBoundArrayClose( toArray( out.err_bnds_norm ), tc.err_bnds_norm, 'err_bnds_norm' ); // error bound: factor of 2 (tickets 0133, 0145)
	assertBoundArrayClose( toArray( out.err_bnds_comp ), tc.err_bnds_comp, 'err_bnds_comp' ); // error bound: factor of 2 (tickets 0133, 0145)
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

test( 'zla_porfsx_extended: basic_upper_3x3', function t() {
	const A = new Complex128Array( HPD_3X3 );
	const B = new Complex128Array( UNIT_RHS_3 );
	const out = runCase( 'upper', 3, 1, A, B, {} );
	checkFull( out, 'basic_upper_3x3' );
});

test( 'zla_porfsx_extended: basic_lower_3x3', function t() {
	const A = new Complex128Array( HPD_3X3 );
	const B = new Complex128Array( UNIT_RHS_3 );
	const out = runCase( 'lower', 3, 1, A, B, {} );
	checkFull( out, 'basic_lower_3x3' );
});

test( 'zla_porfsx_extended: multi_rhs_upper_3x3', function t() {
	const A = new Complex128Array( HPD_3X3 );
	const B = new Complex128Array([
		1.0,
		0.0,
		2.0,
		1.0,
		3.0,
		0.0,
		4.0,
		0.0,
		5.0,
		-1.0,
		6.0,
		0.0
	]);
	const out = runCase( 'upper', 3, 2, A, B, {} );
	checkFull( out, 'multi_rhs_upper_3x3' );
});

test( 'zla_porfsx_extended: colequ_upper_3x3', function t() {
	const A = new Complex128Array( HPD_3X3 );
	const B = new Complex128Array( UNIT_RHS_3 );
	const out = runCase( 'upper', 3, 1, A, B, {
		'colequ': true,
		'c': 0.5
	});
	checkFull( out, 'colequ_upper_3x3' );
});

test( 'zla_porfsx_extended: n_norms_zero_upper_3x3', function t() {
	let i;
	const A = new Complex128Array( HPD_3X3 );
	const B = new Complex128Array( UNIT_RHS_3 );
	const out = runCase( 'upper', 3, 1, A, B, {
		'n_norms': 0
	});
	const tc = findCase( 'n_norms_zero_upper_3x3' );
	assert.equal( out.info, tc.info, 'info' );
	assertArrayClose( toArray( out.y ), tc.y, TOL, 'y' );
	assertBoundArrayClose( toArray( out.berr_out ), tc.berr_out, 'berr_out' ); // error bound: factor of 2 (tickets 0133, 0145)
	for ( i = 0; i < out.err_bnds_norm.length; i++ ) {
		assert.equal( out.err_bnds_norm[ i ], 0.0, 'err_bnds_norm not written' );
		assert.equal( out.err_bnds_comp[ i ], 0.0, 'err_bnds_comp not written' );
	}
});

test( 'zla_porfsx_extended: ignore_cwise_upper_3x3', function t() {
	const A = new Complex128Array( HPD_3X3 );
	const B = new Complex128Array( UNIT_RHS_3 );
	const out = runCase( 'upper', 3, 1, A, B, {
		'ignore_cwise': true
	});
	checkFull( out, 'ignore_cwise_upper_3x3' );
});

test( 'zla_porfsx_extended: nrhs=0 quick return', function t() {
	const A = new Complex128Array( HPD_3X3 );
	const B = new Complex128Array( 3 );
	const out = runCase( 'upper', 3, 0, A, B, {} );
	assert.equal( out.info, 0, 'info' );
});

test( 'zla_porfsx_extended: ithresh=1 with near-converged Y leaves loop unbroken', function t() {
	let info, i;
	const A = new Complex128Array( HPD_3X3 );
	const B = new Complex128Array( UNIT_RHS_3 );
	const AF = new Complex128Array( reinterpret( A, 0 ) );
	const RES = new Complex128Array( 3 );
	const DY = new Complex128Array( 3 );
	const YT = new Complex128Array( 3 );
	const berr_out = new Float64Array( 1 );
	const cArr = new Float64Array( 3 );
	const ebn = new Float64Array( 3 );
	const ebc = new Float64Array( 3 );
	const AYB = new Float64Array( 3 );
	for ( i = 0; i < 3; i++ ) {
		cArr[ i ] = 1.0;
	}
	info = zpotrf( 'upper', 3, AF, 1, 3, 0 );
	assert.equal( info, 0, 'zpotrf' );
	const Y = new Complex128Array([
		0.26,
		-0.07,
		0.13,
		0.14,
		0.45,
		-0.06
	]);
	info = base( PREC_TYPE, 'upper', 3, 1, A, 1, 3, 0, AF, 1, 3, 0, false, cArr, 1, 0, B, 1, 3, 0, Y, 1, 3, 0, berr_out, 1, 0, 2, ebn, 1, 1, 0, ebc, 1, 1, 0, RES, 1, 0, AYB, 1, 0, DY, 1, 0, YT, 1, 0, 1e-20, 1, 0.5, 0.25, false );
	assert.equal( info, 0, 'info' );
});

test( 'zla_porfsx_extended: ithresh=1 diverging initial Y breaks via z_state unstable', function t() {
	let info, i;
	const A = new Complex128Array( HPD_3X3 );
	const B = new Complex128Array( UNIT_RHS_3 );
	const AF = new Complex128Array( reinterpret( A, 0 ) );
	const RES = new Complex128Array( 3 );
	const DY = new Complex128Array( 3 );
	const YT = new Complex128Array( 3 );
	const berr_out = new Float64Array( 1 );
	const cArr = new Float64Array( 3 );
	const ebn = new Float64Array( 3 );
	const ebc = new Float64Array( 3 );
	const AYB = new Float64Array( 3 );
	for ( i = 0; i < 3; i++ ) {
		cArr[ i ] = 1.0;
	}
	info = zpotrf( 'upper', 3, AF, 1, 3, 0 );
	assert.equal( info, 0, 'zpotrf' );
	const Y = new Complex128Array([
		10.0,
		10.0,
		10.0,
		10.0,
		10.0,
		10.0
	]);
	info = base( PREC_TYPE, 'upper', 3, 1, A, 1, 3, 0, AF, 1, 3, 0, false, cArr, 1, 0, B, 1, 3, 0, Y, 1, 3, 0, berr_out, 1, 0, 2, ebn, 1, 1, 0, ebc, 1, 1, 0, RES, 1, 0, AYB, 1, 0, DY, 1, 0, YT, 1, 0, 1.0, 1, 0.5, 0.25, false );
	assert.equal( info, 0, 'info' );
});

test( 'zla_porfsx_extended: all-zero initial Y exercises normx==0 branch', function t() {
	let info, i;
	const A = new Complex128Array( HPD_3X3 );
	const B = new Complex128Array( UNIT_RHS_3 );
	const AF = new Complex128Array( reinterpret( A, 0 ) );
	const Y = new Complex128Array( 3 );
	const RES = new Complex128Array( 3 );
	const DY = new Complex128Array( 3 );
	const YT = new Complex128Array( 3 );
	const berr_out = new Float64Array( 1 );
	const cArr = new Float64Array( 3 );
	const ebn = new Float64Array( 3 );
	const ebc = new Float64Array( 3 );
	const AYB = new Float64Array( 3 );
	for ( i = 0; i < 3; i++ ) {
		cArr[ i ] = 1.0;
	}
	info = zpotrf( 'upper', 3, AF, 1, 3, 0 );
	assert.equal( info, 0, 'zpotrf' );
	info = base( PREC_TYPE, 'upper', 3, 1, A, 1, 3, 0, AF, 1, 3, 0, false, cArr, 1, 0, B, 1, 3, 0, Y, 1, 3, 0, berr_out, 1, 0, 2, ebn, 1, 1, 0, ebc, 1, 1, 0, RES, 1, 0, AYB, 1, 0, DY, 1, 0, YT, 1, 0, 1.0, 10, 0.5, 0.25, false );
	assert.equal( info, 0, 'info' );
});

test( 'zla_porfsx_extended: Y with zero entries exercises yk==0 branch', function t() {
	let info, i;
	const A = new Complex128Array( HPD_3X3 );
	const B = new Complex128Array([
		0.0,
		0.0,
		1.0,
		0.0,
		1.0,
		0.0
	]);
	const AF = new Complex128Array( reinterpret( A, 0 ) );
	const RES = new Complex128Array( 3 );
	const DY = new Complex128Array( 3 );
	const YT = new Complex128Array( 3 );
	const berr_out = new Float64Array( 1 );
	const cArr = new Float64Array( 3 );
	const ebn = new Float64Array( 3 );
	const ebc = new Float64Array( 3 );
	const AYB = new Float64Array( 3 );
	for ( i = 0; i < 3; i++ ) {
		cArr[ i ] = 1.0;
	}
	info = zpotrf( 'upper', 3, AF, 1, 3, 0 );
	assert.equal( info, 0, 'zpotrf' );
	const Y = new Complex128Array([
		0.0,
		0.0,
		1.0,
		0.0,
		1.0,
		0.0
	]);
	info = base( PREC_TYPE, 'upper', 3, 1, A, 1, 3, 0, AF, 1, 3, 0, false, cArr, 1, 0, B, 1, 3, 0, Y, 1, 3, 0, berr_out, 1, 0, 2, ebn, 1, 1, 0, ebc, 1, 1, 0, RES, 1, 0, AYB, 1, 0, DY, 1, 0, YT, 1, 0, 1.0, 10, 0.5, 0.25, false );
	assert.equal( info, 0, 'info' );
});

test( 'zla_porfsx_extended: negative prec_type early return', function t() {
	let i;
	const A = new Complex128Array( HPD_3X3 );
	const B = new Complex128Array( UNIT_RHS_3 );
	const Y = new Complex128Array( 3 );
	const RES = new Complex128Array( 3 );
	const DY = new Complex128Array( 3 );
	const YT = new Complex128Array( 3 );
	const berr_out = new Float64Array( 1 );
	const cArr = new Float64Array( 3 );
	const ebn = new Float64Array( 3 );
	const ebc = new Float64Array( 3 );
	const AYB = new Float64Array( 3 );
	const info = base( -1, 'upper', 3, 1, A, 1, 3, 0, A, 1, 3, 0, false, cArr, 1, 0, B, 1, 3, 0, Y, 1, 3, 0, berr_out, 1, 0, 2, ebn, 1, 1, 0, ebc, 1, 1, 0, RES, 1, 0, AYB, 1, 0, DY, 1, 0, YT, 1, 0, 1.0, 10, 0.5, 0.25, false );
	assert.equal( info, 0, 'early return info' );
	const yv = reinterpret( Y, 0 );
	for ( i = 0; i < yv.length; i++ ) {
		assert.equal( yv[ i ], 0.0, 'Y untouched' );
	}
});

test( 'zla_porfsx_extended: normwise bound is frozen when x converges before the componentwise loop stops', function t() {
	// A = I (its Cholesky factor is I), b = [1, 1e-17], initial y = [1, 0.9e-17]. Iteration 1: dy = b - y, so dx_x = |dy_2| <= eps (x converges, final_dx_x = dx_x) while dz_z = |dy_2|/|y_2| ~ 0.11 keeps the componentwise state working. Iteration 2: dy ~ 0, z converges and the loop exits. The reported normwise bound must be the dx_x of iteration 1, not the (smaller) dx_x of the last iteration:
	const A = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] );
	const AF = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] );
	const B = new Complex128Array( [ 1.0, 0.0, 1e-17, 0.0 ] );
	const Y = new Complex128Array( [ 1.0, 0.0, 0.9e-17, 0.0 ] );
	const expected = 1e-17 - 0.9e-17;
	const ERR_BNDS_NORM = new Float64Array( 3 );
	const ERR_BNDS_COMP = new Float64Array( 3 );
	const info = base( 2, 'upper', 2, 1, A, 1, 2, 0, AF, 1, 2, 0, false, new Float64Array( 2 ), 1, 0, B, 1, 2, 0, Y, 1, 2, 0, new Float64Array( 1 ), 1, 0, 2, ERR_BNDS_NORM, 1, 1, 0, ERR_BNDS_COMP, 1, 1, 0, new Complex128Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, new Complex128Array( 2 ), 1, 0, new Complex128Array( 2 ), 1, 0, 1.0, 10, 0.5, 0.25, false );
	assert.equal( info, 0 );
	assert.equal( reinterpret( Y, 0 )[ 2 ], 1e-17 );
	assert.equal( ERR_BNDS_NORM[ 1 ], expected );
	assert.equal( ERR_BNDS_COMP[ 1 ], 0.0 );
});
